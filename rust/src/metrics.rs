//! Clustering agreement and embedding quality metrics.
//!
//! `ari` and `nmi` come from leiden-rs (`nmi` uses arithmetic-mean
//! normalization, matching sklearn's default). `silhouette` is implemented here.

use rayon::prelude::*;
use nalgebra_sparse::csr::CsrMatrix;
use std::collections::{HashMap, BTreeMap};

pub use leiden_rs::metrics::{ari, nmi};

/// Exact euclidean silhouette. `x` is row-major n×d; `labels` are cluster ids.
/// Cells in singleton clusters get silhouette 0 (sklearn convention).
/// Returns (mean, per-cell values).
pub fn silhouette(x: &[f32], n: usize, d: usize, labels: &[u32]) -> (f64, Vec<f64>) {
    assert_eq!(x.len(), n * d);
    assert_eq!(labels.len(), n);
    let mut members: BTreeMap<u32, Vec<usize>> = Default::default();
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

/// Newman-Girvan modularity using adjacency weights.
pub fn modularity(adj: &CsrMatrix<f32>, labels: &[u32]) -> f64 {
    let n = adj.nrows();
    if n == 0 || labels.len() != n {
        return 0.0;
    }
    let mut total_weight = 0.0;
    let mut degrees = vec![0.0; n];
    for (i, row) in adj.row_iter().enumerate() {
        let deg: f32 = row.values().iter().sum();
        degrees[i] = deg as f64;
        total_weight += deg as f64;
    }
    if total_weight <= 0.0 {
        return 0.0;
    }
    let two_m = total_weight;
    let mut inner_sum = 0.0;
    for (i, row) in adj.row_iter().enumerate() {
        let li = labels[i];
        if li == u32::MAX {
            continue;
        }
        for (&j, &w) in row.col_indices().iter().zip(row.values()) {
            let lj = labels[j];
            if lj == li && lj != u32::MAX {
                inner_sum += w as f64 - (degrees[i] * degrees[j]) / two_m;
            }
        }
    }
    inner_sum / two_m
}

/// Davies-Bouldin index for embedding and labels.
pub fn davies_bouldin(x: &[f32], n: usize, d: usize, labels: &[u32]) -> f64 {
    assert_eq!(x.len(), n * d);
    assert_eq!(labels.len(), n);
    let mut members: BTreeMap<u32, Vec<usize>> = Default::default();
    for (i, &l) in labels.iter().enumerate() {
        if l != u32::MAX {
            members.entry(l).or_default().push(i);
        }
    }
    let k = members.len();
    if k <= 1 {
        return 0.0;
    }

    let mut centroids: BTreeMap<u32, Vec<f64>> = Default::default();
    let mut dispersions: BTreeMap<u32, f64> = Default::default();

    for (&l, indices) in &members {
        let mut centroid = vec![0.0; d];
        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            for (c_val, &val) in centroid.iter_mut().zip(row) {
                *c_val += val as f64;
            }
        }
        let count = indices.len() as f64;
        for c_val in &mut centroid {
            *c_val /= count;
        }

        let mut disp = 0.0;
        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            let dist_sq = row.iter()
                .zip(&centroid)
                .map(|(p, c)| {
                    let t = *p as f64 - c;
                    t * t
                })
                .sum::<f64>();
            disp += dist_sq.sqrt();
        }
        disp /= count;

        centroids.insert(l, centroid);
        dispersions.insert(l, disp);
    }

    let labels_vec: Vec<u32> = members.keys().cloned().collect();
    let mut db_sum = 0.0;

    for &l_i in &labels_vec {
        let c_i = &centroids[&l_i];
        let s_i = dispersions[&l_i];
        let mut max_r = 0.0;
        for &l_j in &labels_vec {
            if l_i == l_j {
                continue;
            }
            let c_j = &centroids[&l_j];
            let s_j = dispersions[&l_j];
            let dist_c = c_i.iter()
                .zip(c_j)
                .map(|(p, q)| {
                    let t = p - q;
                    t * t
                })
                .sum::<f64>()
                .sqrt();
            let r_ij = if dist_c > 0.0 { (s_i + s_j) / dist_c } else { 0.0 };
            if r_ij > max_r {
                max_r = r_ij;
            }
        }
        db_sum += max_r;
    }

    db_sum / k as f64
}

/// Calinski-Harabasz index (Variance Ratio Criterion).
pub fn calinski_harabasz(x: &[f32], n: usize, d: usize, labels: &[u32]) -> f64 {
    assert_eq!(x.len(), n * d);
    assert_eq!(labels.len(), n);
    let mut members: BTreeMap<u32, Vec<usize>> = Default::default();
    for (i, &l) in labels.iter().enumerate() {
        if l != u32::MAX {
            members.entry(l).or_default().push(i);
        }
    }
    let k = members.len();
    let valid_n = members.values().map(|v| v.len()).sum::<usize>();
    if k <= 1 || valid_n <= k {
        return 0.0;
    }

    let mut global_centroid = vec![0.0; d];
    for (_, indices) in &members {
        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            for (c_val, &val) in global_centroid.iter_mut().zip(row) {
                *c_val += val as f64;
            }
        }
    }
    let n_f = valid_n as f64;
    for c_val in &mut global_centroid {
        *c_val /= n_f;
    }

    let mut ss_b = 0.0;
    let mut ss_w = 0.0;

    for (_, indices) in &members {
        let mut centroid = vec![0.0; d];
        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            for (c_val, &val) in centroid.iter_mut().zip(row) {
                *c_val += val as f64;
            }
        }
        let cluster_n = indices.len() as f64;
        for c_val in &mut centroid {
            *c_val /= cluster_n;
        }

        let dist_to_global = centroid.iter()
            .zip(&global_centroid)
            .map(|(p, q)| {
                let t = p - q;
                t * t
            })
            .sum::<f64>();
        ss_b += cluster_n * dist_to_global;

        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            let dist_to_centroid = row.iter()
                .zip(&centroid)
                .map(|(p, c)| {
                    let t = *p as f64 - c;
                    t * t
                })
                .sum::<f64>();
            ss_w += dist_to_centroid;
        }
    }

    if ss_w == 0.0 {
        return 0.0;
    }

    (ss_b / (k as f64 - 1.0)) / (ss_w / (n_f - k as f64))
}

/// Cluster sizes mapping.
pub fn cluster_sizes(labels: &[u32]) -> HashMap<u32, usize> {
    let mut sizes = HashMap::new();
    for &l in labels {
        *sizes.entry(l).or_default() += 1;
    }
    sizes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_silhouette_basic() {
        let x = vec![0.0, 0.0, 1.0, 1.0, 10.0, 10.0, 11.0, 11.0];
        let labels = vec![0, 0, 1, 1];
        let (mean, _) = silhouette(&x, 4, 2, &labels);
        assert!(mean > 0.0);
    }
}
