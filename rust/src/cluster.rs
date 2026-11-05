//! Leiden community detection on a symmetric CSR graph via `leiden-rs`.

use leiden_rs::{GraphDataBuilder, Leiden, LeidenConfig, QualityType};
use nalgebra_sparse::csr::CsrMatrix;

/// Run Leiden (modularity, RB γ = `resolution`) on the upper triangle of `adj`.
///
/// `n_iterations = -1` means iterate until the partition is unchanged; this is
/// mapped to a large `max_iterations` cap because leiden-rs has no such sentinel.
/// Clusters are relabelled 0-based by decreasing size (scanpy ordering). Clusters
/// smaller than `min_cluster_size` are labelled `u32::MAX` (snapatac2 uses `-1`);
/// `0` disables the filter.
pub fn leiden(
    adj: &CsrMatrix<f32>,
    resolution: f64,
    n_iterations: i32,
    seed: u64,
    min_cluster_size: usize,
) -> Vec<u32> {
    let n = adj.nrows();
    let mut builder = GraphDataBuilder::new(n);
    for (i, row) in adj.row_iter().enumerate() {
        for (&j, &w) in row.col_indices().iter().zip(row.values()) {
            if j > i {
                builder
                    .add_edge(i, j, w as f64)
                    .expect("valid edge from CSR");
            }
        }
    }
    let graph = builder.build().expect("graph build");
    let max_iterations = if n_iterations < 0 {
        10_000
    } else {
        n_iterations as usize
    };
    let config = LeidenConfig::builder()
        .resolution(resolution)
        .seed(seed)
        .quality(QualityType::RBConfiguration)
        .max_iterations(max_iterations)
        .build();
    let out = Leiden::new(config).run(&graph).expect("leiden run");
    relabel_by_size(out.partition.as_slice(), min_cluster_size)
}

/// Relabel communities 0..k by decreasing size; clusters below `min_size` → `u32::MAX`.
pub fn relabel_by_size(labels: &[usize], min_size: usize) -> Vec<u32> {
    let mut sizes: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for &l in labels {
        *sizes.entry(l).or_insert(0) += 1;
    }
    let mut order: Vec<(usize, usize)> = sizes.into_iter().collect();
    // Decreasing size, then smallest original label for a deterministic tie-break.
    order.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let mut map = std::collections::HashMap::new();
    let mut next = 0u32;
    for (label, size) in order {
        if size >= min_size {
            map.insert(label, next);
            next += 1;
        }
    }
    labels
        .iter()
        .map(|l| map.get(l).copied().unwrap_or(u32::MAX))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two 10-cliques joined by a single edge must split into exactly 2 clusters.
    #[test]
    fn two_cliques_joined_by_one_edge_give_two_clusters() {
        let n = 20;
        let mut trip: Vec<(usize, usize, f32)> = Vec::new();
        for block in [0usize, 10] {
            for i in block..block + 10 {
                for j in block..block + 10 {
                    if i != j {
                        trip.push((i, j, 1.0));
                    }
                }
            }
        }
        trip.push((9, 10, 1.0));
        trip.push((10, 9, 1.0));
        trip.sort_by_key(|t| (t.0, t.1));
        let mut offsets = vec![0usize; n + 1];
        for t in &trip {
            offsets[t.0 + 1] += 1;
        }
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }
        let cols: Vec<usize> = trip.iter().map(|t| t.1).collect();
        let vals: Vec<f32> = trip.iter().map(|t| t.2).collect();
        let adj = CsrMatrix::try_from_csr_data(n, n, offsets, cols, vals).unwrap();

        let labels = leiden(&adj, 1.0, -1, 0, 0);
        let distinct: std::collections::HashSet<u32> = labels.iter().copied().collect();
        assert_eq!(distinct.len(), 2, "labels {labels:?}");
        assert!(labels[..10].iter().all(|&l| l == labels[0]));
        assert!(labels[10..].iter().all(|&l| l == labels[10]));
        assert_ne!(labels[0], labels[10]);
    }

    #[test]
    fn relabel_orders_by_size_and_drops_small() {
        // label 7 has 3 cells, label 2 has 1 cell, label 5 has 2 cells.
        let out = relabel_by_size(&[7, 7, 7, 2, 5, 5], 2);
        assert_eq!(out, vec![0, 0, 0, u32::MAX, 1, 1]);
    }
}
