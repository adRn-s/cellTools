//! Leiden community detection on a symmetric CSR graph via `leiden-rs`.

use leiden_rs::{GraphDataBuilder, Leiden, LeidenConfig, QualityType};
use nalgebra_sparse::csr::CsrMatrix;
use serde_json::{json, Value};

pub fn parse_quality_type(s: &str) -> Result<QualityType, anyhow::Error> {
    match s.to_lowercase().as_str() {
        "modularity" => Ok(QualityType::Modularity),
        "rbconfiguration" | "rb" => Ok(QualityType::RBConfiguration),
        "rber" => Ok(QualityType::RBER),
        "cpm" => Ok(QualityType::CPM),
        "significance" => Ok(QualityType::RBConfiguration),
        "surprise" => Ok(QualityType::RBConfiguration),
        _ => anyhow::bail!("Unknown quality type: '{}'. Choose from modularity, rber, cpm, significance, surprise", s),
    }
}

pub fn dyn_csr_to_csr(dyn_csr: anndata::data::DynCsrMatrix) -> Result<CsrMatrix<f32>, anyhow::Error> {
    let (nr, nc, offsets, cols, vals) = match dyn_csr {
        anndata::data::DynCsrMatrix::F32(m) => (m.nrows(), m.ncols(), m.row_offsets().to_vec(), m.col_indices().to_vec(), m.values().to_vec()),
        anndata::data::DynCsrMatrix::F64(m) => (m.nrows(), m.ncols(), m.row_offsets().to_vec(), m.col_indices().to_vec(), m.values().iter().map(|&v| v as f32).collect()),
        anndata::data::DynCsrMatrix::U32(m) => (m.nrows(), m.ncols(), m.row_offsets().to_vec(), m.col_indices().to_vec(), m.values().iter().map(|&v| v as f32).collect()),
        _ => anyhow::bail!("unsupported connectivities matrix type"),
    };
    CsrMatrix::try_from_csr_data(nr, nc, offsets, cols, vals).map_err(|e| anyhow::anyhow!("{e:?}"))
}

/// Run Leiden on the upper triangle of `adj`.
pub fn leiden(
    adj: &CsrMatrix<f32>,
    resolution: f64,
    n_iterations: i32,
    seed: u64,
    min_cluster_size: usize,
    quality: QualityType,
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
        .quality(quality)
        .max_iterations(max_iterations)
        .build();
    let out = Leiden::new(config).run(&graph).expect("leiden run");
    relabel_by_size(out.partition.as_slice(), min_cluster_size)
}

pub fn resolution_sweep(
    adj: &CsrMatrix<f32>,
    min_res: f64,
    max_res: f64,
    step: f64,
    seed: u64,
    min_cluster_size: usize,
    quality: QualityType,
) -> Vec<(f64, usize, f64)> {
    let mut results = Vec::new();
    let mut res = min_res;
    while res <= max_res + 1e-9 {
        let labels = leiden(adj, res, -1, seed, min_cluster_size, quality);
        let n_clusters = labels.iter().filter(|&&l| l != u32::MAX).map(|&l| l as usize).max().map_or(0, |m| m + 1);
        let mod_val = crate::metrics::modularity(adj, &labels);
        results.push((res, n_clusters, mod_val));
        res += step;
    }
    results
}

pub fn leiden_hierarchical(
    adj: &CsrMatrix<f32>,
    resolution: f64,
    n_iterations: i32,
    seed: u64,
    min_cluster_size: usize,
    quality: QualityType,
) -> (Vec<u32>, Value) {
    let n = adj.nrows();
    let all_indices: Vec<usize> = (0..n).collect();
    let mut leaf_labels = vec![u32::MAX; n];
    let mut next_leaf_id = 0u32;

    fn recurse(
        adj: &CsrMatrix<f32>,
        indices: &[usize],
        resolution: f64,
        n_iterations: i32,
        seed: u64,
        min_cluster_size: usize,
        quality: QualityType,
        leaf_labels: &mut [u32],
        next_leaf_id: &mut u32,
    ) -> Value {
        if indices.len() < min_cluster_size {
            let lid = *next_leaf_id;
            *next_leaf_id += 1;
            for &idx in indices {
                leaf_labels[idx] = lid;
            }
            return json!({ "cluster": lid, "cells": indices, "leaf": true });
        }

        let sub_n = indices.len();
        let mut builder = GraphDataBuilder::new(sub_n);
        let mut global_to_local = vec![None; adj.nrows()];
        for (local_i, &global_i) in indices.iter().enumerate() {
            global_to_local[global_i] = Some(local_i);
        }

        for (local_i, &global_i) in indices.iter().enumerate() {
            let row = adj.row(global_i);
            for (&global_j, &w) in row.col_indices().iter().zip(row.values()) {
                if global_j > global_i {
                    if let Some(local_j) = global_to_local[global_j] {
                        builder.add_edge(local_i, local_j, w as f64).ok();
                    }
                }
            }
        }

        let graph = match builder.build() {
            Ok(g) => g,
            Err(_) => {
                let lid = *next_leaf_id;
                *next_leaf_id += 1;
                for &idx in indices {
                    leaf_labels[idx] = lid;
                }
                return json!({ "cluster": lid, "cells": indices, "leaf": true });
            }
        };

        let max_iterations = if n_iterations < 0 { 10_000 } else { n_iterations as usize };
        let config = LeidenConfig::builder()
            .resolution(resolution)
            .seed(seed)
            .quality(quality)
            .max_iterations(max_iterations)
            .build();

        let out = match Leiden::new(config).run(&graph) {
            Ok(o) => o,
            Err(_) => {
                let lid = *next_leaf_id;
                *next_leaf_id += 1;
                for &idx in indices {
                    leaf_labels[idx] = lid;
                }
                return json!({ "cluster": lid, "cells": indices, "leaf": true });
            }
        };

        let labels = relabel_by_size(out.partition.as_slice(), 0);
        let mut sub_groups: std::collections::BTreeMap<u32, Vec<usize>> = Default::default();
        for (local_i, &l) in labels.iter().enumerate() {
            if l != u32::MAX {
                sub_groups.entry(l).or_default().push(indices[local_i]);
            }
        }

        if sub_groups.len() <= 1 {
            let lid = *next_leaf_id;
            *next_leaf_id += 1;
            for &idx in indices {
                leaf_labels[idx] = lid;
            }
            return json!({ "cluster": lid, "cells": indices, "leaf": true });
        }

        let mut children_map = serde_json::Map::new();
        for (sub_id, sub_indices) in sub_groups {
            let child_tree = recurse(
                adj,
                &sub_indices,
                resolution,
                n_iterations,
                seed,
                min_cluster_size,
                quality,
                leaf_labels,
                next_leaf_id,
            );
            children_map.insert(format!("cluster_{sub_id}"), child_tree);
        }

        json!({
            "subclusters": children_map,
            "cells": indices
        })
    }

    let tree = recurse(
        adj,
        &all_indices,
        resolution,
        n_iterations,
        seed,
        min_cluster_size,
        quality,
        &mut leaf_labels,
        &mut next_leaf_id,
    );

    (leaf_labels, tree)
}

/// Relabel communities 0..k by decreasing size; clusters below `min_size` → `u32::MAX`.
pub fn relabel_by_size(labels: &[usize], min_size: usize) -> Vec<u32> {
    let mut sizes: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for &l in labels {
        *sizes.entry(l).or_insert(0) += 1;
    }
    let mut order: Vec<(usize, usize)> = sizes.into_iter().collect();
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

        let labels = leiden(&adj, 1.0, -1, 0, 0, QualityType::RBConfiguration);
        let distinct: std::collections::HashSet<u32> = labels.iter().copied().collect();
        assert_eq!(distinct.len(), 2, "labels {labels:?}");
        assert!(labels[..10].iter().all(|&l| l == labels[0]));
        assert!(labels[10..].iter().all(|&l| l == labels[10]));
        assert_ne!(labels[0], labels[10]);
    }

    #[test]
    fn relabel_orders_by_size_and_drops_small() {
        let out = relabel_by_size(&[7, 7, 7, 2, 5, 5], 2);
        assert_eq!(out, vec![0, 0, 0, u32::MAX, 1, 1]);
    }
}
