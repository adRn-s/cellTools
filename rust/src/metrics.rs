//! Clustering agreement and embedding quality metrics.
//!
//! `ari` and `nmi` come from leiden-rs (`nmi` uses arithmetic-mean
//! normalization, matching sklearn's default). `silhouette` is implemented here.

use rayon::prelude::*;

pub use leiden_rs::metrics::{ari, nmi};

/// Exact euclidean silhouette. `x` is row-major n×d; `labels` are cluster ids.
/// Cells in singleton clusters get silhouette 0 (sklearn convention).
/// Returns (mean, per-cell values).
pub fn silhouette(x: &[f32], n: usize, d: usize, labels: &[u32]) -> (f64, Vec<f64>) {
    assert_eq!(x.len(), n * d);
    assert_eq!(labels.len(), n);
    let mut members: std::collections::BTreeMap<u32, Vec<usize>> = Default::default();
    for (i, &l) in labels.iter().enumerate() {
        members.entry(l).or_default().push(i);
    }
    let dist = |a: usize, b: usize| -> f64 {
        let (ra, rb) = (&x[a * d..(a + 1) * d], &x[b * d..(b + 1) * d]);
        ra.iter()
            .zip(rb)
            .map(|(p, q)| {
                let t = (p - q) as f64;
                t * t
            })
            .sum::<f64>()
            .sqrt()
    };
    let per: Vec<f64> = (0..n)
        .into_par_iter()
        .map(|i| {
            let own = labels[i];
            let own_members = &members[&own];
            if own_members.len() <= 1 {
                return 0.0;
            }
            let a = own_members.iter().filter(|&&j| j != i).map(|&j| dist(i, j)).sum::<f64>()
                / (own_members.len() - 1) as f64;
            let b = members
                .iter()
                .filter(|(l, _)| **l != own)
                .map(|(_, mem)| mem.iter().map(|&j| dist(i, j)).sum::<f64>() / mem.len() as f64)
                .fold(f64::INFINITY, f64::min);
            if !b.is_finite() {
                return 0.0;
            }
            (b - a) / a.max(b)
        })
        .collect();
    let mean = per.iter().sum::<f64>() / n.max(1) as f64;
    (mean, per)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn silhouette_three_tight_blobs_is_near_one() {
        // Three blobs far apart on a line: silhouette ≈ 1 for every cell.
        let mut x = Vec::new();
        let mut labels = Vec::new();
        for (c, centre) in [0.0f32, 100.0, 200.0].iter().enumerate() {
            for k in 0..4 {
                x.push(centre + 0.01 * k as f32);
                labels.push(c as u32);
            }
        }
        let (mean, per) = silhouette(&x, 12, 1, &labels);
        assert!(mean > 0.99, "mean {mean}");
        assert_eq!(per.len(), 12);
    }

    #[test]
    fn silhouette_singleton_is_zero() {
        let x = vec![0.0f32, 1.0, 10.0];
        let (_, per) = silhouette(&x, 3, 1, &[0, 0, 1]);
        assert_eq!(per[2], 0.0);
    }

    #[test]
    fn ari_perfect_and_nmi_perfect_on_relabelled_partition() {
        // Same partition with different label ids must score 1.0.
        let a = [0usize, 0, 1, 1, 2, 2];
        let b = [2usize, 2, 0, 0, 1, 1];
        assert!((ari(&a, &b) - 1.0).abs() < 1e-9);
        assert!((nmi(&a, &b) - 1.0).abs() < 1e-9);
    }
}
