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

/// Count distribution used for the null of the overlap-locus count.
#[derive(Copy, Clone, Debug, PartialEq)]
pub enum NullModel {
    /// variance = mu
    Poisson,
    /// negative binomial, variance = mu + phi mu^2 (overdispersion grows with depth)
    Nb2,
    /// quasi-Poisson as a negative binomial, variance = mu (1 + d) (overdispersion proportional to the mean)
    Nb1,
}

/// `ln Gamma(x)` for x > 0 (Lanczos, g = 7).
pub fn ln_gamma(x: f64) -> f64 {
    const C: [f64; 9] = [
        0.999_999_999_999_809_9, 676.520_368_121_885_1, -1_259.139_216_722_402_8, 771.323_428_777_653_1,
        -176.615_029_162_140_6, 12.507_343_278_686_905, -0.138_571_095_265_720_12, 9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let t = x + 7.5;
    let a = C.iter().enumerate().skip(1).fold(C[0], |acc, (i, c)| acc + c / (x + i as f64));
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

/// `ln P(X = k)` for a negative binomial with mean `mu` and variance `mu + phi mu^2` (Poisson when `phi` is 0).
pub fn nb_lpmf(k: u64, mu: f64, phi: f64) -> f64 {
    let kf = k as f64;
    if phi <= 1e-9 {
        return kf * mu.ln() - mu - ln_gamma(kf + 1.0);
    }
    let r = 1.0 / phi;
    ln_gamma(kf + r) - ln_gamma(r) - ln_gamma(kf + 1.0) + r * (r / (r + mu)).ln() + kf * (mu / (r + mu)).ln()
}

/// Upper tail under `m` with parameter `par` (`phi` for Nb2, `d` for Nb1, ignored for Poisson).
pub fn model_sf(m: NullModel, k: u64, mu: f64, par: f64) -> f64 {
    match m {
        NullModel::Poisson => poisson_sf(k, mu),
        NullModel::Nb2 => nb_sf(k, mu, par),
        NullModel::Nb1 => nb_sf(k, mu, if mu > 0.0 { par / mu } else { 0.0 }),
    }
}

fn model_lpmf(m: NullModel, k: u64, mu: f64, par: f64) -> f64 {
    match m {
        NullModel::Poisson => nb_lpmf(k, mu, 0.0),
        NullModel::Nb2 => nb_lpmf(k, mu, par),
        NullModel::Nb1 => nb_lpmf(k, mu, par / mu),
    }
}

/// The fraction `frac` of the `use_` cells with the lowest Pearson residual: surviving doublets sit in the tail and would
/// inflate any dispersion fitted on them.
pub fn trimmed(o: &[f64], mu: &[f64], use_: &[bool], frac: f64) -> Vec<bool> {
    let mut z: Vec<(f64, usize)> = (0..o.len()).filter(|&i| use_[i] && mu[i] > 0.0).map(|i| ((o[i] - mu[i]) / mu[i].sqrt(), i)).collect();
    z.sort_by(|x, y| x.0.total_cmp(&y.0));
    let keep = ((z.len() as f64 * frac).ceil() as usize).max(1).min(z.len());
    let mut out = vec![false; o.len()];
    for &(_, i) in &z[..keep] {
        out[i] = true;
    }
    out
}

/// Log-likelihood of the counts of the `set` cells under `m` with `par`.
pub fn model_loglik(m: NullModel, o: &[f64], mu: &[f64], par: f64, set: &[bool]) -> f64 {
    (0..o.len()).filter(|&i| set[i] && mu[i] > 0.0).map(|i| model_lpmf(m, o[i] as u64, mu[i], par)).sum()
}

/// Maximum-likelihood (Nb2) or Pearson-moment (Nb1) dispersion over the trimmed `use_` cells; 0 for Poisson or
/// when the data are not overdispersed. Likelihood weighting keeps the many shallow cells from being swamped by a
/// few deep ones.
pub fn fit_par(m: NullModel, o: &[f64], mu: &[f64], use_: &[bool], frac: f64) -> f64 {
    let set = trimmed(o, mu, use_, frac);
    let idx: Vec<usize> = (0..o.len()).filter(|&i| set[i] && mu[i] > 0.0).collect();
    if idx.is_empty() {
        return 0.0;
    }
    match m {
        NullModel::Poisson => 0.0,
        NullModel::Nb1 => (idx.iter().map(|&i| (o[i] - mu[i]).powi(2) / mu[i]).sum::<f64>() / idx.len() as f64 - 1.0).max(0.0),
        NullModel::Nb2 => {
            let ll = |lp: f64| model_loglik(NullModel::Nb2, o, mu, lp.exp(), &set);
            let (mut lo, mut hi) = ((1e-4f64).ln(), (20.0f64).ln());
            let g = 0.618_033_988_749_895;
            let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
            let (mut f1, mut f2) = (ll(x1), ll(x2));
            for _ in 0..60 {
                if f1 < f2 {
                    lo = x1;
                    x1 = x2;
                    f1 = f2;
                    x2 = lo + g * (hi - lo);
                    f2 = ll(x2);
                } else {
                    hi = x2;
                    x2 = x1;
                    f2 = f1;
                    x1 = hi - g * (hi - lo);
                    f1 = ll(x1);
                }
            }
            let phi = ((lo + hi) / 2.0).exp();
            if ll((lo + hi) / 2.0) > model_loglik(NullModel::Poisson, o, mu, 0.0, &set) { phi } else { 0.0 }
        }
    }
}

/// How many fragments a cell needs to be scored.
#[derive(Debug, PartialEq)]
pub enum MinFragments {
    /// Cells whose expected overlap loci under the fitted null reach `--min-expected-loci`.
    Auto,
    Fixed(u64),
}

pub fn parse_min_fragments(s: &str) -> Result<MinFragments, String> {
    if s == "auto" {
        return Ok(MinFragments::Auto);
    }
    s.parse::<u64>().map(MinFragments::Fixed).map_err(|_| format!("invalid --min-fragments '{s}' (non-negative integer or 'auto')"))
}

/// Indices of the cells with `n_frag > 0` whose expected loci `exp(a + b ln n)` reach `min_expected`.
pub fn select_by_expected(n_frag: &[u64], a: f64, b: f64, min_expected: f64) -> Vec<usize> {
    (0..n_frag.len()).filter(|&i| n_frag[i] > 0 && (a + b * (n_frag[i] as f64).ln()).exp() >= min_expected).collect()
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
    fn ln_gamma_and_nb_pmf_are_normalised() {
        assert!((ln_gamma(5.0) - 24f64.ln()).abs() < 1e-10 && (ln_gamma(0.5) - std::f64::consts::PI.sqrt().ln()).abs() < 1e-10);
        let tot: f64 = (0..400).map(|k| nb_lpmf(k, 7.0, 0.3).exp()).sum();
        assert!((tot - 1.0).abs() < 1e-9, "{tot}");
    }

    #[test]
    fn fitted_dispersion_recovers_nb_and_is_zero_for_poisson() {
        // deterministic NB-like and Poisson-like counts from quantiles of the model
        let mu: Vec<f64> = (0..400).map(|i| 1.0 + (i % 40) as f64 * 0.5).collect();
        let quant = |m: f64, phi: f64, u: f64| (0..2000u64).find(|&k| 1.0 - nb_sf(k + 1, m, phi) >= u).unwrap_or(2000) as f64;
        let us: Vec<f64> = (0..400).map(|i| ((i * 37 % 400) as f64 + 0.5) / 400.0).collect();
        let on: Vec<f64> = (0..400).map(|i| quant(mu[i], 0.4, us[i])).collect();
        let op: Vec<f64> = (0..400).map(|i| quant(mu[i], 0.0, us[i])).collect();
        let all = vec![true; 400];
        let phi = fit_par(NullModel::Nb2, &on, &mu, &all, 0.9);
        assert!(phi > 0.15 && phi < 0.6, "phi {phi}");
        assert!(fit_par(NullModel::Nb2, &op, &mu, &all, 0.9) < 0.05);
        assert!(fit_par(NullModel::Nb1, &on, &mu, &all, 0.9) > 0.5);
    }

    #[test]
    fn bh_is_monotone_and_bounded() {
        let q = bh(&[0.01, 0.04, 0.03, 0.5]);
        assert!((q[0] - 0.04).abs() < 1e-12 && (q[2] - 0.16 / 3.0).abs() < 1e-12 && (q[1] - 0.16 / 3.0).abs() < 1e-12 && (q[3] - 0.5).abs() < 1e-12);
    }

    #[test]
    fn min_fragments_parsing() {
        assert_eq!(parse_min_fragments("auto"), Ok(MinFragments::Auto));
        assert_eq!(parse_min_fragments("500"), Ok(MinFragments::Fixed(500)));
        assert!(parse_min_fragments("-1").is_err());
        assert!(parse_min_fragments("many").is_err());
    }

    #[test]
    fn expected_selection_cuts_by_depth() {
        // mu = exp(-12 + 1.5 ln n) = n^1.5 e-12*... : reaches 1 at n = e^(12/1.5) = e^8 ~ 2981
        let n: Vec<u64> = vec![0, 100, 1000, 2900, 3000, 20000];
        assert_eq!(select_by_expected(&n, -12.0, 1.5, 1.0), vec![4, 5]);
        // lower bar admits more cells; zero-fragment cells never count
        assert_eq!(select_by_expected(&n, -12.0, 1.5, 0.01), vec![2, 3, 4, 5]);
        assert!(select_by_expected(&n, 0.0, 0.0, 0.5).iter().all(|&i| n[i] > 0));
    }
}
