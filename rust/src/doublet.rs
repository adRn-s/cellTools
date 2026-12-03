//! Scrublet-style doublet scoring: pair simulation, neighbour-based scores, histogram threshold.
//!
//! Pure functions, no I/O. `scDoublet-rna-rs` wires them to the AnnData store.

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
    let n = knn.n();
    let n_sim = n - n_obs;
    let r = n_sim as f64 / n_obs as f64;
    let k = knn.k;
    let score = |i: usize| {
        let nd = knn.idx[i * k..(i + 1) * k].iter().filter(|&&j| j as usize >= n_obs).count();
        bayes_score(nd, k, r, rho)
    };
    ((0..n_obs).map(score).collect(), (n_obs..n).map(score).collect())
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
    fn pairs_are_distinct_and_deterministic() {
        let a = simulate_pairs(10, 500, 7);
        assert_eq!(a, simulate_pairs(10, 500, 7));
        assert_ne!(a, simulate_pairs(10, 500, 8));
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
}
