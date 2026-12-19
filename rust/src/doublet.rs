//! Scrublet-style doublet scoring: pair simulation, neighbour-based scores, histogram threshold.
//!
//! Pure functions, no I/O. `cellDoublet-rna-rs` wires them to the AnnData store.

use crate::graph::Knn;
use anyhow::{bail, Result};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

/// `n_sim` random pairs of distinct observed cells `(a, b)`, deterministic for a seed.
pub fn simulate_pairs(n_obs: usize, n_sim: usize, seed: u64) -> Vec<(u32, u32)> {
    assert!(n_obs >= 2, "need at least two cells to simulate doublets");
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    (0..n_sim)
        .map(|_| {
            let a = rng.random_range(0..n_obs);
            let mut b = rng.random_range(0..n_obs - 1);
            if b >= a {
                b += 1;
            }
            (a as u32, b as u32)
        })
        .collect()
}

/// `n_sim` pairs `(a, b)` of observed cells in different clusters (`labels[i]` is the cluster of cell `i`), deterministic
/// for a seed. `a` is a uniform cell; `b` is uniform over the cells outside `a`'s cluster, so no simulated doublet is a
/// homotypic pair. A longer request extends a shorter one. Errors with fewer than two clusters.
pub fn simulate_pairs_cross(labels: &[u32], n_sim: usize, seed: u64) -> Result<Vec<(u32, u32)>> {
    let n = labels.len();
    if n < 2 {
        bail!("need at least two cells to simulate doublets");
    }
    // cells sorted by cluster: group g is order[start..start + len]
    let mut order: Vec<u32> = (0..n as u32).collect();
    order.sort_by_key(|&i| labels[i as usize]);
    let mut groups: Vec<(usize, usize)> = Vec::new();
    let mut group_of = vec![0usize; n];
    for (p, &cell) in order.iter().enumerate() {
        if p == 0 || labels[order[p - 1] as usize] != labels[cell as usize] {
            groups.push((p, 0));
        }
        let g = groups.len() - 1;
        groups[g].1 += 1;
        group_of[cell as usize] = g;
    }
    if groups.len() < 2 {
        bail!(
            "cross-cluster doublet simulation needs at least two clusters (got {})",
            groups.len()
        );
    }
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    Ok((0..n_sim)
        .map(|_| {
            let a = rng.random_range(0..n);
            let (start, len) = groups[group_of[a]];
            // positions outside the group: [0, start) then [start + len, n)
            let r = rng.random_range(0..n - len);
            let p = if r < start { r } else { r + len };
            (a as u32, order[p])
        })
        .collect())
}

/// Scrublet's neighbour count for the combined (observed + simulated) kNN:
/// `round(k * (1 + n_sim / n_obs))`.
pub fn adjusted_k(k: usize, n_obs: usize, n_sim: usize) -> usize {
    (k as f64 * (1.0 + n_sim as f64 / n_obs as f64)).round() as usize
}

/// Scrublet's default `n_neighbors`: `round(0.5 * sqrt(n_obs))`, at least 1.
pub fn default_n_neighbors(n_obs: usize) -> usize {
    ((0.5 * (n_obs as f64).sqrt()).round() as usize).max(1)
}

/// Scrublet's Bayesian doublet score from the simulated-neighbour count `n_sim_neigh` out of
/// `k_adj` neighbours, simulated-to-observed ratio `r` and expected doublet rate `rho`.
pub fn bayes_score(n_sim_neigh: usize, k_adj: usize, r: f64, rho: f64) -> f64 {
    let q = (n_sim_neigh as f64 + 1.0) / (k_adj as f64 + 2.0);
    q * rho / r / (1.0 - rho - q * (1.0 - rho - rho / r))
}

/// Scores for the first `n_obs` rows (observed) and the remaining rows (simulated) of a kNN built
/// on the stacked matrix `[observed; simulated]` with `knn.k == k_adj` neighbours per row.
pub fn knn_scores(knn: &Knn, n_obs: usize, rho: f64) -> (Vec<f64>, Vec<f64>) {
    knn_scores_k(knn, n_obs, rho, knn.k)
}

/// Same as [`knn_scores`] but from the `k` nearest of the `knn.k` stored neighbours (rows are sorted by
/// distance), so one wide kNN serves every smaller neighbour count.
pub fn knn_scores_k(knn: &Knn, n_obs: usize, rho: f64, k: usize) -> (Vec<f64>, Vec<f64>) {
    let n = knn.n();
    let n_sim = n - n_obs;
    let r = n_sim as f64 / n_obs as f64;
    let kk = knn.k;
    let score = |i: usize| {
        let nd = knn.idx[i * kk..i * kk + k].iter().filter(|&&j| j as usize >= n_obs).count();
        bayes_score(nd, k, r, rho)
    };
    ((0..n_obs).map(score).collect(), (n_obs..n).map(score).collect())
}

/// Probability that a random simulated-doublet score exceeds a random observed score (ties count one half):
/// the Mann-Whitney AUC of simulated against observed. 0.5 = the simulated doublets are not told apart.
pub fn auc(obs: &[f64], sim: &[f64]) -> f64 {
    if obs.is_empty() || sim.is_empty() {
        return f64::NAN;
    }
    let mut o: Vec<f64> = obs.iter().copied().filter(|x| x.is_finite()).collect();
    o.sort_by(|a, b| a.total_cmp(b));
    let mut acc = 0.0;
    for &s in sim {
        let lt = o.partition_point(|&x| x < s);
        let le = o.partition_point(|&x| x <= s);
        acc += lt as f64 + 0.5 * (le - lt) as f64;
    }
    acc / (o.len() as f64 * sim.len() as f64)
}

/// Largest adjusted neighbour count a candidate may need (memory of the wide kNN).
const MAX_K_ADJ: usize = 1200;

/// Candidate neighbour counts around `k0` (x0.18, 0.25, 0.35, 0.5, 0.7, 1, 1.4, 2, 2.8, 4), at least 2, sorted and
/// distinct, whose adjusted count still fits in the stacked kNN of `n_obs + n_sim` rows and in `MAX_K_ADJ`.
pub fn k_grid(k0: usize, n_obs: usize, n_sim: usize) -> Vec<usize> {
    let mut g: Vec<usize> = [0.18, 0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0]
        .iter()
        .map(|f| ((k0 as f64 * f).round() as usize).max(2))
        .filter(|&k| adjusted_k(k, n_obs, n_sim) < n_obs + n_sim && adjusted_k(k, n_obs, n_sim) <= MAX_K_ADJ)
        .collect();
    g.sort_unstable();
    g.dedup();
    g
}

/// How the neighbour count is judged.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum KCriterion {
    /// Held-out AUC of simulated against observed scores (larger is better).
    Auc,
    /// Leave-one-out log-loss of the observed-vs-simulated label under the kNN probability (smaller is better).
    Logloss,
    /// In-sample deviance + 2 N/k (kNN effective degrees of freedom N/k).
    Aic,
    /// In-sample deviance + ln(N) N/k.
    Bic,
}

pub fn parse_k_criterion(s: &str) -> Result<KCriterion> {
    match s {
        "auc" => Ok(KCriterion::Auc),
        "logloss" => Ok(KCriterion::Logloss),
        "aic" => Ok(KCriterion::Aic),
        "bic" => Ok(KCriterion::Bic),
        _ => bail!("invalid --k-criterion '{s}' (auc, logloss, aic or bic)"),
    }
}

/// Likelihood criterion of the `k`-neighbour kNN classifier of the label "simulated" among the stacked rows
/// (`0..n_obs` observed, the rest simulated); smaller is better. The probability for a row is
/// `(c + 1) / (k + 2)` with `c` simulated among its `k` nearest neighbours (itself excluded: leave-one-out, `Logloss`),
/// or `(c + y + 0.5) / (k + 2)` counting the row itself (in-sample, `Aic`/`Bic`, which add the penalty
/// `2 N / (k + 1)` resp. `ln N N / (k + 1)` for the smoother's effective degrees of freedom).
pub fn knn_criterion(knn: &Knn, n_obs: usize, k: usize, crit: KCriterion) -> f64 {
    let n = knn.n();
    let kk = knn.k;
    let mut ll = 0.0;
    for i in 0..n {
        let y = (i >= n_obs) as usize;
        let c = knn.idx[i * kk..i * kk + k].iter().filter(|&&j| j as usize >= n_obs).count();
        let p = match crit {
            KCriterion::Logloss | KCriterion::Auc => (c as f64 + 1.0) / (k as f64 + 2.0),
            _ => ((c + y) as f64 + 0.5) / (k as f64 + 2.0),
        };
        ll += if y == 1 { p.ln() } else { (1.0 - p).ln() };
    }
    let edf = n as f64 / (k as f64 + 1.0);
    match crit {
        KCriterion::Logloss | KCriterion::Auc => -ll,
        KCriterion::Aic => -2.0 * ll + 2.0 * edf,
        KCriterion::Bic => -2.0 * ll + (n as f64).ln() * edf,
    }
}

/// Pick the grid value with the smallest [`knn_criterion`] at its adjusted count; a candidate within `delta` of the
/// best is as good, so the one closest to `k0` (in ratio) wins. Returns the choice and `(k, criterion)` per candidate.
pub fn choose_k_likelihood(knn: &Knn, n_obs: usize, grid: &[usize], k0: usize, crit: KCriterion, delta: f64) -> (usize, Vec<(usize, f64)>) {
    let n_sim = knn.n() - n_obs;
    let table: Vec<(usize, f64)> = grid.iter().map(|&k| (k, knn_criterion(knn, n_obs, adjusted_k(k, n_obs, n_sim), crit))).collect();
    let best = table.iter().map(|t| t.1).fold(f64::INFINITY, f64::min);
    let dist = |k: usize| (k as f64 / k0 as f64).ln().abs();
    let k = table
        .iter()
        .filter(|t| t.1 <= best + delta)
        .min_by(|a, b| dist(a.0).total_cmp(&dist(b.0)).then(a.0.cmp(&b.0)))
        .map(|t| t.0)
        .unwrap_or(k0);
    (k, table)
}

/// Out-of-sample separation at `k_ref` neighbours: rows `0..n_obs` are observed, `n_obs..n_obs + n_ref` the
/// reference simulated doublets and the rest held-out simulated doublets. Every observed and held-out row is scored
/// from its `k_ref` nearest neighbours among observed + reference rows (held-out rows are skipped), and the result
/// is the [`auc`] of the held-out simulated scores against the observed scores. Scoring a simulated doublet against
/// the others that it sits among would reward ever smaller k; held out, a k that is too small is noisy and one that
/// is too large blurs the neighbourhoods, so the optimum is interior. A row whose stored neighbours run out before
/// `k_ref` are found is scored with the ones it has.
pub fn heldout_auc(knn: &Knn, n_obs: usize, n_ref: usize, rho: f64, k_ref: usize) -> f64 {
    let n = knn.n();
    let ref_end = n_obs + n_ref;
    let r = n_ref as f64 / n_obs as f64;
    let kk = knn.k;
    let score = |i: usize| {
        let (mut taken, mut nd) = (0usize, 0usize);
        for &j in &knn.idx[i * kk..(i + 1) * kk] {
            let j = j as usize;
            if j >= ref_end {
                continue;
            }
            taken += 1;
            nd += (j >= n_obs) as usize;
            if taken == k_ref {
                break;
            }
        }
        bayes_score(nd, taken, r, rho)
    };
    let obs: Vec<f64> = (0..n_obs).map(score).collect();
    let held: Vec<f64> = (ref_end..n).map(score).collect();
    auc(&obs, &held)
}

/// Among the `grid` neighbour counts pick the one where held-out simulated doublets are best separated from the
/// observed cells (largest [`heldout_auc`]; the reference holds `n_ref` simulated rows, so its adjusted count is
/// `k * (1 + n_ref / n_obs)`). A candidate within `TOL` of the best AUC is as good, so the one closest to `k0`
/// (in ratio) wins: the default is only left for a clear gain. Returns the choice and `(k, auc)` per candidate.
pub fn choose_k(knn: &Knn, n_obs: usize, n_ref: usize, rho: f64, grid: &[usize], k0: usize) -> (usize, Vec<(usize, f64)>) {
    const TOL: f64 = 0.002;
    let table: Vec<(usize, f64)> = grid.iter().map(|&k| (k, heldout_auc(knn, n_obs, n_ref, rho, adjusted_k(k, n_obs, n_ref)))).collect();
    let best = table.iter().map(|t| t.1).fold(f64::NEG_INFINITY, f64::max);
    let dist = |k: usize| (k as f64 / k0 as f64).ln().abs();
    let k = table
        .iter()
        .filter(|t| t.1 >= best - TOL)
        .min_by(|a, b| dist(a.0).total_cmp(&dist(b.0)).then(a.0.cmp(&b.0)))
        .map(|t| t.0)
        .unwrap_or(k0);
    (k, table)
}

/// Spearman rank correlation (ties get their average rank); NaN for fewer than 2 values or a constant input.
pub fn spearman(a: &[f64], b: &[f64]) -> f64 {
    fn ranks(x: &[f64]) -> Vec<f64> {
        let mut o: Vec<usize> = (0..x.len()).collect();
        o.sort_by(|&i, &j| x[i].total_cmp(&x[j]));
        let mut r = vec![0.0; x.len()];
        let mut i = 0;
        while i < o.len() {
            let mut j = i;
            while j + 1 < o.len() && x[o[j + 1]] == x[o[i]] {
                j += 1;
            }
            for &t in &o[i..=j] {
                r[t] = (i + j) as f64 / 2.0;
            }
            i = j + 1;
        }
        r
    }
    let n = a.len();
    if n < 2 || n != b.len() {
        return f64::NAN;
    }
    let (ra, rb) = (ranks(a), ranks(b));
    let (ma, mb) = (ra.iter().sum::<f64>() / n as f64, rb.iter().sum::<f64>() / n as f64);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for i in 0..n {
        sab += (ra[i] - ma) * (rb[i] - mb);
        saa += (ra[i] - ma).powi(2);
        sbb += (rb[i] - mb).powi(2);
    }
    sab / (saa * sbb).sqrt()
}

/// Spearman-Brown prophecy: the simulated-to-observed ratio at which the scores reach reliability `target`, given
/// the correlation `rho_half` between scores from two independent simulated sets of ratio `r_half` each
/// (`m` pooled copies have reliability `m rho / (1 + (m - 1) rho)`; the pooled set has `r_half * m` per observed cell
/// when each half is one unit). Infinite when the halves do not correlate.
pub fn prophecy_ratio(rho_half: f64, r_half: f64, target: f64) -> f64 {
    if !(rho_half > 0.0) {
        return f64::INFINITY;
    }
    if rho_half >= 1.0 {
        return r_half;
    }
    r_half * target * (1.0 - rho_half) / (rho_half * (1.0 - target))
}

/// Histogram of `xs` with `nbins` equal bins over `[lo, hi]`; the last bin includes `hi`.
pub fn histogram(xs: &[f64], nbins: usize, lo: f64, hi: f64) -> Vec<usize> {
    let mut h = vec![0usize; nbins];
    let w = (hi - lo) / nbins as f64;
    for &x in xs {
        let b = if w > 0.0 { (((x - lo) / w).floor() as isize).clamp(0, nbins as isize - 1) as usize } else { 0 };
        h[b] += 1;
    }
    h
}

/// Local maxima of `h`, borders excluded, plateaus reported at their middle (skimage semantics).
fn local_maxima(h: &[f64]) -> Vec<usize> {
    let n = h.len();
    let mut out = Vec::new();
    let mut i = 1;
    while i + 1 < n {
        if h[i - 1] < h[i] {
            let mut j = i;
            while j + 1 < n && h[j + 1] == h[i] {
                j += 1;
            }
            if j + 1 < n && h[j + 1] < h[i] {
                out.push((i + j) / 2);
            }
            i = j + 1;
        } else {
            i += 1;
        }
    }
    out
}

/// 3-point uniform filter, zero outside the array (the histogram is empty beyond its range).
fn smooth3(h: &[f64]) -> Vec<f64> {
    let n = h.len();
    (0..n)
        .map(|i| {
            let l = if i == 0 { 0.0 } else { h[i - 1] };
            let r = if i + 1 == n { 0.0 } else { h[i + 1] };
            (l + h[i] + r) / 3.0
        })
        .collect()
}

/// Scrublet's automatic threshold (skimage `threshold_minimum`): smooth the 256-bin histogram of the
/// simulated-doublet scores until it has at most two maxima; the threshold is the bin centre of the
/// minimum between them. Errors if the histogram never shows two modes (unimodal or constant).
///
/// One deliberate difference from skimage: the histogram is zero-padded by one bin per side and
/// smoothed with zero boundaries, instead of reflected boundaries with border bins excluded. With
/// reflection a mode near the histogram edge drifts into the border and is lost, leaving two
/// spurious maxima inside the other mode (seen on a two-population synthetic set).
pub fn threshold_minimum(scores: &[f64]) -> Result<f64> {
    const NBINS: usize = 256;
    const MAX_ITER: usize = 10_000;
    // The valley must be below this fraction of the lower of the two peaks.
    const MIN_DIP: f64 = 0.8;
    // Each side of the valley must hold at least this share of the simulated scores.
    const MIN_MASS: f64 = 0.02;
    if scores.is_empty() {
        bail!("no simulated-doublet scores");
    }
    let lo = scores.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !(hi > lo) {
        bail!("simulated-doublet scores are constant ({lo}): not bimodal");
    }
    let w = (hi - lo) / NBINS as f64;
    let raw = histogram(scores, NBINS, lo, hi);
    let mut h: Vec<f64> = std::iter::once(0.0)
        .chain(raw.iter().map(|&c| c as f64))
        .chain(std::iter::once(0.0))
        .collect();
    let mut maxima = Vec::new();
    for _ in 0..MAX_ITER {
        h = smooth3(&h);
        maxima = local_maxima(&h);
        if maxima.len() < 3 {
            break;
        }
    }
    if maxima.len() != 2 {
        bail!("smoothed histogram of simulated-doublet scores has {} maximum/maxima, need exactly 2: not bimodal", maxima.len());
    }
    // h carries one padding bin on the left: bin i of the histogram is h[i + 1].
    let (a, b) = (maxima[0], maxima[1]);
    let mut min_i = a;
    for i in a..=b {
        if h[i] < h[min_i] {
            min_i = i;
        }
    }
    // Two maxima inside one noisy mode also stop the smoothing loop; demand a real dip.
    let lower_peak = h[a].min(h[b]);
    if h[min_i] > MIN_DIP * lower_peak {
        bail!(
            "smoothed histogram of simulated-doublet scores has two maxima but no clear valley \
(valley {:.1} vs lower peak {:.1}, need < {:.0}%): not bimodal",
            h[min_i],
            lower_peak,
            100.0 * MIN_DIP
        );
    }
    // A stray tail bump is not a mode: each side of the valley must hold a real share of the scores.
    let left = raw[..min_i - 1].iter().sum::<usize>() as f64 / scores.len() as f64;
    if left < MIN_MASS || 1.0 - left < MIN_MASS {
        bail!(
            "smoothed histogram of simulated-doublet scores has two maxima, but one side of the valley \
holds only {:.1}% of the scores (need >= {:.0}% each side): not bimodal",
            100.0 * left.min(1.0 - left),
            100.0 * MIN_MASS
        );
    }
    Ok(lo + w * ((min_i - 1) as f64 + 0.5))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-normal-ish samples (sum of uniforms) around `mu`.
    fn blob(seed: u64, n: usize, mu: f64, sd: f64) -> Vec<f64> {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        (0..n)
            .map(|_| {
                let s: f64 = (0..12).map(|_| rng.random::<f64>()).sum::<f64>() - 6.0;
                (mu + sd * s).clamp(0.0, 1.0)
            })
            .collect()
    }

    #[test]
    fn threshold_bimodal_lands_between_modes() {
        let mut s = blob(1, 4000, 0.15, 0.05);
        s.extend(blob(2, 1500, 0.75, 0.07));
        let t = threshold_minimum(&s).unwrap();
        assert!(t > 0.3 && t < 0.6, "threshold {t}");
    }

    #[test]
    fn threshold_unimodal_errors() {
        let s = blob(3, 5000, 0.4, 0.08);
        let e = threshold_minimum(&s).unwrap_err().to_string();
        assert!(e.contains("not bimodal"), "{e}");
    }

    #[test]
    fn threshold_constant_errors() {
        assert!(threshold_minimum(&[0.2; 50]).is_err());
        assert!(threshold_minimum(&[]).is_err());
    }

    #[test]
    fn auc_hand_values() {
        assert_eq!(auc(&[0.1, 0.2], &[0.5, 0.6]), 1.0);
        assert_eq!(auc(&[0.5, 0.6], &[0.1, 0.2]), 0.0);
        assert_eq!(auc(&[0.3, 0.3], &[0.3]), 0.5);
        // sim 0.25 beats one of two observed
        assert!((auc(&[0.1, 0.4], &[0.25]) - 0.5).abs() < 1e-12);
        assert!(auc(&[], &[0.1]).is_nan());
    }

    #[test]
    fn grid_is_sorted_distinct_and_feasible() {
        let g = k_grid(50, 1000, 2000);
        assert_eq!(g, vec![9, 13, 18, 25, 35, 50, 70, 100, 140, 200]);
        // tiny k0 collapses duplicates, floor of 2
        assert_eq!(k_grid(2, 1000, 2000), vec![2, 3, 4, 6, 8]);
        // adjusted k = k * 3 must stay below 300: only k <= 99 fit
        assert!(k_grid(50, 100, 200).iter().all(|&k| adjusted_k(k, 100, 200) < 300));
    }

    /// kNN where observed cells 0..n_obs and simulated rows follow; `near` rows list simulated neighbours first.
    fn knn_from(rows: Vec<Vec<u32>>) -> Knn {
        let k = rows[0].len();
        Knn { idx: rows.concat(), dist: vec![0.0; k * rows.len()], k }
    }

    #[test]
    fn prefix_scores_use_nearest_neighbours_only() {
        // 2 observed (0,1), 2 simulated (2,3), k = 4. Row 0: nearest two are simulated, farthest two observed.
        let knn = knn_from(vec![vec![2, 3, 1, 1], vec![0, 0, 2, 3], vec![3, 0, 1, 0], vec![2, 0, 1, 0]]);
        let (o4, _) = knn_scores_k(&knn, 2, 0.1, 4);
        let (o2, _) = knn_scores_k(&knn, 2, 0.1, 2);
        assert!(o2[0] > o4[0]);
        assert!(o2[1] < o4[1]);
        assert_eq!(knn_scores(&knn, 2, 0.1).0, o4);
    }

    #[test]
    fn heldout_scores_skip_heldout_neighbours() {
        // observed 0,1; reference sims 2,3; held-out sims 4,5; adjusted k_ref = 2 (r = 1).
        let knn = knn_from(vec![
            vec![1, 4, 1, 1], // obs 0: held-out 4 skipped -> {1, 1}: no simulated neighbour
            vec![0, 5, 0, 0],
            vec![0, 1, 0, 1],
            vec![0, 1, 0, 1],
            vec![2, 3, 0, 1], // held-out sims sit among the reference simulated ones
            vec![3, 2, 0, 1],
        ]);
        assert_eq!(heldout_auc(&knn, 2, 2, 0.1, 2), 1.0);
        // a held-out row that only sees observed cells is not told apart: ties -> 0.5
        let blind = knn_from(vec![vec![1, 1], vec![0, 0], vec![0, 1], vec![0, 1], vec![0, 1], vec![0, 1]]);
        assert_eq!(heldout_auc(&blind, 2, 2, 0.1, 2), 0.5);
    }

    #[test]
    fn choose_k_leaves_default_only_for_a_clear_gain() {
        // k=1 (adjusted 2) separates held-out from observed perfectly; k=2 (adjusted 4) reaches past the
        // clean neighbours and ties everything, so the smaller k wins over a default of 2.
        let w = |v: Vec<u32>| v.into_iter().cycle().take(8).collect::<Vec<u32>>();
        let knn = knn_from(vec![
            w(vec![1, 1, 2, 3]),
            w(vec![0, 0, 2, 3]),
            w(vec![0, 1]),
            w(vec![0, 1]),
            w(vec![2, 3, 0, 1]),
            w(vec![3, 2, 0, 1]),
        ]);
        let (k, tab) = choose_k(&knn, 2, 2, 0.1, &[1, 2], 2);
        assert_eq!(k, 1, "{tab:?}");
        assert!((tab[0].1 - 1.0).abs() < 1e-12 && (tab[1].1 - 0.5).abs() < 1e-12, "{tab:?}");
        // identical rows everywhere: all AUC 0.5, the default stays
        let flat = knn_from(vec![w(vec![0, 1]); 6]);
        assert_eq!(choose_k(&flat, 2, 2, 0.1, &[1, 2], 2).0, 2);
    }

    #[test]
    fn likelihood_criteria_prefer_the_k_that_predicts_the_label() {
        // 4 observed (0-3), 4 simulated (4-7), 4 neighbours each: the nearest two share the row's class, the other
        // two are the opposite class, so k=2 predicts the label and k=4 is uninformative.
        let obs = |_| vec![1, 2, 4, 5];
        let sim = |_| vec![5, 6, 0, 1];
        let rows: Vec<Vec<u32>> = (0..4).map(obs).chain((0..4).map(sim)).collect();
        let knn = knn_from(rows);
        for crit in [KCriterion::Logloss, KCriterion::Aic, KCriterion::Bic] {
            let c2 = knn_criterion(&knn, 4, 2, crit);
            let c4 = knn_criterion(&knn, 4, 4, crit);
            assert!(c2 < c4, "{crit:?}: {c2} vs {c4}");
        }
        // grid k=1 (adjusted 2) predicts the label, k=2 (adjusted 4) does not: the smaller wins over k0=2 ...
        let (k, tab) = choose_k_likelihood(&knn, 4, &[1, 2], 2, KCriterion::Logloss, 0.0);
        assert_eq!(k, 1, "{tab:?}");
        // ... unless the tolerance is wide enough to call them equal, then the one nearest k0 stays
        assert_eq!(choose_k_likelihood(&knn, 4, &[1, 2], 2, KCriterion::Logloss, 1e6).0, 2);
        assert!(parse_k_criterion("bic").is_ok() && parse_k_criterion("x").is_err());
    }

    #[test]
    fn spearman_and_prophecy() {
        assert!((spearman(&[1.0, 2.0, 3.0, 4.0], &[10.0, 20.0, 30.0, 400.0]) - 1.0).abs() < 1e-12);
        assert!((spearman(&[1.0, 2.0, 3.0], &[3.0, 2.0, 1.0]) + 1.0).abs() < 1e-12);
        assert!(spearman(&[1.0, 1.0, 1.0], &[1.0, 2.0, 3.0]).is_nan());
        // ties share an average rank: x = [1,1,2], y = [1,2,3] -> ranks (0.5,0.5,2) vs (0,1,2)
        let r = spearman(&[1.0, 1.0, 2.0], &[1.0, 2.0, 3.0]);
        assert!((r - 0.8660254037844387).abs() < 1e-9, "{r}");
        // halves already at the target: the ratio of one half; weaker halves need proportionally more
        assert!((prophecy_ratio(0.95, 0.5, 0.95) - 0.5).abs() < 1e-12);
        assert!((prophecy_ratio(0.9, 0.5, 0.95) - 0.5 * 0.95 * 0.1 / (0.9 * 0.05)).abs() < 1e-12);
        assert!(prophecy_ratio(0.0, 0.5, 0.95).is_infinite());
        assert!(prophecy_ratio(0.8, 0.5, 0.95) > prophecy_ratio(0.9, 0.5, 0.95));
    }

    #[test]
    fn pairs_are_distinct_and_deterministic() {
        let a = simulate_pairs(10, 500, 7);
        assert_eq!(a, simulate_pairs(10, 500, 7));
        assert_ne!(a, simulate_pairs(10, 500, 8));
        // a longer list extends a shorter one (auto sim-ratio relies on it)
        assert_eq!(a[..200], simulate_pairs(10, 200, 7)[..]);
        assert!(a.iter().all(|&(x, y)| x != y && x < 10 && y < 10));
    }

    #[test]
    fn scrublet_defaults_and_score() {
        assert_eq!(default_n_neighbors(10_000), 50);
        assert_eq!(adjusted_k(50, 10_000, 20_000), 150);
        // Hand value: q=(30+1)/(150+2), r=2, rho=0.06.
        let q = 31.0 / 152.0;
        let want = q * 0.06 / 2.0 / (1.0 - 0.06 - q * (1.0 - 0.06 - 0.03));
        assert!((bayes_score(30, 150, 2.0, 0.06) - want).abs() < 1e-15);
        // more simulated neighbours -> higher score
        assert!(bayes_score(100, 150, 2.0, 0.06) > bayes_score(10, 150, 2.0, 0.06));
    }

    #[test]
    fn random_pairs_fixed_seed() {
        // stream of --sim-mode random: pinned so the default cannot change silently
        assert_eq!(
            simulate_pairs(100, 6, 7),
            vec![(14, 16), (18, 16), (27, 70), (3, 72), (7, 60), (81, 35)]
        );
    }

    #[test]
    fn cross_cluster_pairs_cross_clusters() {
        // one big cluster, three small ones and a singleton
        let labels: Vec<u32> = (0..400)
            .map(|i| match i {
                0..250 => 0,
                250..399 => 1 + (i % 3) as u32,
                _ => 9,
            })
            .collect();
        let pairs = simulate_pairs_cross(&labels, 5000, 3).unwrap();
        assert_eq!(pairs.len(), 5000);
        for &(a, b) in &pairs {
            assert_ne!(labels[a as usize], labels[b as usize], "homotypic pair {a} {b}");
        }
        // same seed, same pairs; a longer request extends the shorter one
        assert_eq!(simulate_pairs_cross(&labels, 5000, 3).unwrap(), pairs);
        assert_eq!(simulate_pairs_cross(&labels, 100, 3).unwrap(), pairs[..100]);
        assert_ne!(simulate_pairs_cross(&labels, 100, 4).unwrap(), pairs[..100]);
    }

    #[test]
    fn cross_cluster_needs_two_clusters() {
        assert!(simulate_pairs_cross(&[5; 10], 3, 0).is_err());
    }
}
