//! AMULET-style doublet statistics (Thibodeau et al. 2021): in a diploid singlet no genomic position is
//! covered by more than two fragments, so cells with many loci covered by three or more fragments are
//! doublets. Pure functions: the locus sweep, a depth-aware Poisson null and Benjamini-Hochberg.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// Number of maximal genomic regions covered by at least three of the half-open fragments `[start, end)`.
/// Sorts `frags` by start.
pub fn count_overlap_loci(frags: &mut [(u32, u32)]) -> u32 {
    frags.sort_unstable();
    let mut ends: BinaryHeap<Reverse<u32>> = BinaryHeap::new();
    let mut loci = 0;
    for &(s, e) in frags.iter() {
        while let Some(&Reverse(top)) = ends.peek() {
            if top <= s {
                ends.pop();
            } else {
                break;
            }
        }
        // Coverage can only rise at a start, and only passes from 2 to 3 here, so a locus begins exactly
        // when two fragments are active just before this one starts.
        if ends.len() == 2 {
            loci += 1;
        }
        ends.push(Reverse(e));
    }
    loci
}

/// `P(X >= k)` for `X ~ Poisson(lambda)`.
pub fn poisson_sf(k: u64, lambda: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if lambda <= 0.0 {
        return 0.0;
    }
    let ln_fact: f64 = (2..=k).map(|i| (i as f64).ln()).sum();
    let mut term = (-lambda + k as f64 * lambda.ln() - ln_fact).exp();
    let (mut sum, mut j) = (term, k);
    while term > 1e-18 * sum || j < k + 30 {
        j += 1;
        term *= lambda / j as f64;
        sum += term;
        if j > k + 100_000 {
            break;
        }
    }
    sum.min(1.0)
}

/// `P(X >= k)` for a negative binomial with mean `mu` and variance `mu + phi mu^2`; Poisson when `phi` is 0.
pub fn nb_sf(k: u64, mu: f64, phi: f64) -> f64 {
    if phi <= 1e-9 {
        return poisson_sf(k, mu);
    }
    if k == 0 {
        return 1.0;
    }
    if mu <= 0.0 {
        return 0.0;
    }
    let r = 1.0 / phi;
    let (lq, lp) = ((mu / (r + mu)).ln(), (r / (r + mu)).ln());
    // ln pmf(k) by accumulating the recursion pmf(j+1) = pmf(j) (r+j)/(j+1) mu/(r+mu), then sum the tail upward
    let mut lpmf = r * lp;
    for j in 0..k {
        lpmf += ((r + j as f64) / (j as f64 + 1.0)).ln() + lq;
    }
    let mut term = lpmf.exp();
    let (mut sum, mut j) = (term, k);
    while term > 1e-18 * sum || j < k + 30 {
        term *= (r + j as f64) / (j as f64 + 1.0) * (mu / (r + mu));
        sum += term;
        j += 1;
        if j > k + 1_000_000 {
            break;
        }
    }
    sum.min(1.0)
}

/// Robust moment estimate of the NB dispersion `phi` over the entries with `use_[i]`: `sum((o-mu)^2 - mu) /
/// sum(mu^2)` over the 90% of cells with the lowest Pearson residual, so surviving doublets do not inflate it.
/// A slight underestimate by construction. 0 when under-dispersed.
pub fn nb_dispersion(o: &[f64], mu: &[f64], use_: &[bool]) -> f64 {
    let mut z: Vec<(f64, usize)> = (0..o.len()).filter(|&i| use_[i] && mu[i] > 0.0).map(|i| ((o[i] - mu[i]) / mu[i].sqrt(), i)).collect();
    if z.is_empty() {
        return 0.0;
    }
    z.sort_by(|x, y| x.0.total_cmp(&y.0));
    let keep = ((z.len() as f64 * 0.9).ceil() as usize).max(1);
    let (mut num, mut den) = (0.0, 0.0);
    for &(_, i) in &z[..keep] {
        num += (o[i] - mu[i]).powi(2) - mu[i];
        den += mu[i] * mu[i];
    }
    (num / den).max(0.0)
}

/// Poisson regression `ln(mu_i) = a + b ln(n_i)` by IRLS over the entries with `use_[i]`.
/// Returns `None` when there is no signal to fit (all counts zero) or the system is singular.
pub fn fit_null(n: &[f64], o: &[f64], use_: &[bool]) -> Option<(f64, f64)> {
    let idx: Vec<usize> = (0..n.len()).filter(|&i| use_[i] && n[i] > 0.0).collect();
    if idx.len() < 3 || idx.iter().all(|&i| o[i] == 0.0) {
        return None;
    }
    let x: Vec<f64> = n.iter().map(|&v| v.max(1.0).ln()).collect();
    let (mean_o, mean_x) = (
        idx.iter().map(|&i| o[i]).sum::<f64>() / idx.len() as f64,
        idx.iter().map(|&i| x[i]).sum::<f64>() / idx.len() as f64,
    );
    let (mut a, mut b) = (mean_o.max(1e-3).ln() - mean_x, 1.0);
    for _ in 0..50 {
        let (mut s00, mut s01, mut s11, mut r0, mut r1) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for &i in &idx {
            let mu = (a + b * x[i]).clamp(-30.0, 30.0).exp();
            let z = a + b * x[i] + (o[i] - mu) / mu;
            s00 += mu;
            s01 += mu * x[i];
            s11 += mu * x[i] * x[i];
            r0 += mu * z;
            r1 += mu * x[i] * z;
        }
        let det = s00 * s11 - s01 * s01;
        if det.abs() < 1e-12 {
            return None;
        }
        let (na, nb) = ((r0 * s11 - r1 * s01) / det, (s00 * r1 - s01 * r0) / det);
        let step = (na - a).abs().max((nb - b).abs());
        a = na;
        b = nb;
        if step < 1e-8 {
            break;
        }
    }
    Some((a, b))
}

/// Benjamini-Hochberg adjusted p-values.
pub fn bh(p: &[f64]) -> Vec<f64> {
    let m = p.len();
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| p[a].total_cmp(&p[b]));
    let mut q = vec![0.0; m];
    let mut prev = 1.0f64;
    for (rank, &i) in order.iter().enumerate().rev() {
        prev = prev.min(p[i] * m as f64 / (rank + 1) as f64);
        q[i] = prev;
    }
    q
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_deep_pileups_have_no_loci_and_three_deep_one() {
        let mut two = vec![(100, 300), (150, 350), (400, 600), (400, 600)];
        assert_eq!(count_overlap_loci(&mut two), 0);
        let mut three = vec![(100, 300), (150, 350), (200, 400)];
        assert_eq!(count_overlap_loci(&mut three), 1);
    }

    #[test]
    fn separate_loci_are_counted_separately_and_continuous_ones_once() {
        // two disjoint triple stacks, plus a long run kept at >= 3 by staggered fragments
        let mut f = vec![(0, 100), (10, 100), (20, 100), (1000, 1100), (1010, 1100), (1020, 1100)];
        f.extend([(5000, 5300), (5010, 5300), (5020, 5300), (5200, 5600), (5250, 5600)]);
        assert_eq!(count_overlap_loci(&mut f), 3);
    }

    #[test]
    fn touching_fragments_do_not_overlap() {
        let mut f = vec![(0, 100), (100, 200), (200, 300)];
        assert_eq!(count_overlap_loci(&mut f), 0);
    }

    #[test]
    fn poisson_tail_matches_known_values() {
        assert!((poisson_sf(1, 1.0) - (1.0 - (-1.0f64).exp())).abs() < 1e-12);
        assert!((poisson_sf(3, 2.0) - 0.3233235838).abs() < 1e-9);
        assert!(poisson_sf(50, 2.0) < 1e-40 && poisson_sf(50, 2.0) > 0.0);
    }

    #[test]
    fn null_fit_recovers_a_power_law() {
        let n: Vec<f64> = (0..200).map(|i| 500.0 + 20.0 * i as f64).collect();
        let o: Vec<f64> = n.iter().map(|&v| (1e-6 * v * v).round()).collect();
        let (_, b) = fit_null(&n, &o, &vec![true; 200]).unwrap();
        assert!((b - 2.0).abs() < 0.1, "exponent {b}");
    }

    #[test]
    fn nb_tail_matches_poisson_limit_and_is_heavier() {
        assert!((nb_sf(5, 3.0, 1e-12) - poisson_sf(5, 3.0)).abs() < 1e-12);
        assert!((nb_sf(2, 1.0, 1.0) - 0.25).abs() < 1e-9); // geometric: P(X>=2) = (1/2)^2
        assert!(nb_sf(20, 8.0, 0.2) > poisson_sf(20, 8.0));
    }

    #[test]
    fn bh_is_monotone_and_bounded() {
        let q = bh(&[0.01, 0.04, 0.03, 0.5]);
        assert!((q[0] - 0.04).abs() < 1e-12 && (q[2] - 0.16 / 3.0).abs() < 1e-12 && (q[1] - 0.16 / 3.0).abs() < 1e-12 && (q[3] - 0.5).abs() < 1e-12);
    }
}
