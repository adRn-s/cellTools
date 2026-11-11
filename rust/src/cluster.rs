//! Leiden community detection on a symmetric CSR graph via `single-clustering`.
//!
//! Every run is repeated `restarts` times with seeds `seed..seed+restarts`; the labelling
//! with the highest modularity wins (ties go to the lowest seed).

use nalgebra_sparse::csr::CsrMatrix;
use rayon::prelude::*;
use serde_json::{json, Value};
use single_clustering::community_search::leiden::{
    leiden as run_leiden, modularity, Cpm, LeidenConfig, Objective, ObjectiveKind, Partition,
};
use single_clustering::network::CSRNetwork;

/// Passes per Leiden run; each continues from the previous partition (10 was within noise
/// of 50 on brain10k RNA, 2 left modularity ~0.003 lower).
const N_ITERATIONS: usize = 10;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Quality {
    Modularity,
    Cpm,
}

#[derive(Clone, Copy, Debug)]
pub struct LeidenParams {
    pub resolution: f64,
    pub quality: Quality,
    pub seed: u64,
    /// Number of seeded runs; must be >= 1.
    pub restarts: usize,
    pub min_cluster_size: usize,
}

pub fn parse_quality_type(s: &str) -> Result<Quality, anyhow::Error> {
    match s.to_lowercase().as_str() {
        "modularity" => Ok(Quality::Modularity),
        "cpm" => Ok(Quality::Cpm),
        _ => anyhow::bail!("Unknown quality type: '{}'. Choose from modularity, cpm", s),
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

/// Graph on `indices` (local ids = position in `indices`) from the upper triangle of `adj`.
fn build_graph(adj: &CsrMatrix<f32>, indices: &[usize]) -> Result<CSRNetwork, anyhow::Error> {
    let mut global_to_local = vec![None; adj.nrows()];
    for (local, &global) in indices.iter().enumerate() {
        global_to_local[global] = Some(local);
    }
    let mut edges: Vec<(usize, usize, f64)> = Vec::new();
    for (local_i, &global_i) in indices.iter().enumerate() {
        let row = adj.row(global_i);
        for (&global_j, &w) in row.col_indices().iter().zip(row.values()) {
            if global_j > global_i {
                if let Some(local_j) = global_to_local[global_j] {
                    edges.push((local_i, local_j, w as f64));
                }
            }
        }
    }
    Ok(CSRNetwork::from_edges(indices.len(), &edges)?)
}

/// Run `restarts` seeded Leiden runs on `g`; return the highest-modularity labelling.
fn best_labels(g: &CSRNetwork, p: &LeidenParams) -> Result<Vec<usize>, anyhow::Error> {
    assert!(p.restarts >= 1, "restarts must be >= 1");
    let objective = match p.quality {
        Quality::Modularity => ObjectiveKind::Rb { resolution: p.resolution },
        Quality::Cpm => ObjectiveKind::Cpm { resolution: p.resolution },
    };
    let runs: Vec<Result<(f64, Vec<usize>), anyhow::Error>> = (0..p.restarts as u64)
        .into_par_iter()
        .map(|r| {
            let cfg = LeidenConfig {
                objective,
                seed: Some(p.seed.wrapping_add(r)),
                n_iterations: N_ITERATIONS,
                ..LeidenConfig::default()
            };
            let labels = run_leiden(g, &cfg)?.labels().to_vec();
            let score = match p.quality {
                Quality::Modularity => modularity(g, &labels, p.resolution),
                Quality::Cpm => Cpm::new(p.resolution).quality(&Partition::from_membership(g, &labels)),
            };
            Ok((score, labels))
        })
        .collect();
    let mut best: Option<(f64, Vec<usize>)> = None;
    for run in runs {
        let (q, labels) = run?;
        if best.as_ref().map_or(true, |(bq, _)| q > *bq) {
            best = Some((q, labels));
        }
    }
    Ok(best.expect("restarts >= 1").1)
}

/// Run Leiden on the upper triangle of `adj`.
pub fn leiden(adj: &CsrMatrix<f32>, p: &LeidenParams) -> Vec<u32> {
    let all: Vec<usize> = (0..adj.nrows()).collect();
    let graph = build_graph(adj, &all).expect("graph build");
    let labels = best_labels(&graph, p).expect("leiden run");
    relabel_by_size(&labels, p.min_cluster_size)
}

pub fn resolution_sweep(
    adj: &CsrMatrix<f32>,
    min_res: f64,
    max_res: f64,
    step: f64,
    p: &LeidenParams,
) -> Vec<(f64, usize, f64)> {
    let mut results = Vec::new();
    let mut res = min_res;
    while res <= max_res + 1e-9 {
        let labels = leiden(adj, &LeidenParams { resolution: res, ..*p });
        let n_clusters = labels.iter().filter(|&&l| l != u32::MAX).map(|&l| l as usize).max().map_or(0, |m| m + 1);
        let mod_val = crate::metrics::modularity(adj, &labels);
        results.push((res, n_clusters, mod_val));
        res += step;
    }
    results
}

pub fn leiden_hierarchical(adj: &CsrMatrix<f32>, p: &LeidenParams) -> (Vec<u32>, Value) {
    let n = adj.nrows();
    let all_indices: Vec<usize> = (0..n).collect();
    let mut leaf_labels = vec![u32::MAX; n];
    let mut next_leaf_id = 0u32;

    fn leaf(indices: &[usize], leaf_labels: &mut [u32], next_leaf_id: &mut u32) -> Value {
        let lid = *next_leaf_id;
        *next_leaf_id += 1;
        for &idx in indices {
            leaf_labels[idx] = lid;
        }
        json!({ "cluster": lid, "cells": indices, "leaf": true })
    }

    fn recurse(
        adj: &CsrMatrix<f32>,
        indices: &[usize],
        p: &LeidenParams,
        leaf_labels: &mut [u32],
        next_leaf_id: &mut u32,
    ) -> Value {
        if indices.len() < p.min_cluster_size {
            return leaf(indices, leaf_labels, next_leaf_id);
        }

        let labels = match build_graph(adj, indices).and_then(|g| best_labels(&g, p)) {
            Ok(l) => relabel_by_size(&l, 0),
            Err(_) => return leaf(indices, leaf_labels, next_leaf_id),
        };
        let mut sub_groups: std::collections::BTreeMap<u32, Vec<usize>> = Default::default();
        for (local_i, &l) in labels.iter().enumerate() {
            if l != u32::MAX {
                sub_groups.entry(l).or_default().push(indices[local_i]);
            }
        }

        if sub_groups.len() <= 1 {
            return leaf(indices, leaf_labels, next_leaf_id);
        }

        let mut children_map = serde_json::Map::new();
        for (sub_id, sub_indices) in sub_groups {
            let child_tree = recurse(adj, &sub_indices, p, leaf_labels, next_leaf_id);
            children_map.insert(format!("cluster_{sub_id}"), child_tree);
        }

        json!({
            "subclusters": children_map,
            "cells": indices
        })
    }

    let tree = recurse(adj, &all_indices, p, &mut leaf_labels, &mut next_leaf_id);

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

        let labels = leiden(
            &adj,
            &LeidenParams { resolution: 1.0, quality: Quality::Modularity, seed: 0, restarts: 3, min_cluster_size: 0 },
        );
        let distinct: std::collections::HashSet<u32> = labels.iter().copied().collect();
        assert_eq!(distinct.len(), 2, "labels {labels:?}");
        assert!(labels[..10].iter().all(|&l| l == labels[0]));
        assert!(labels[10..].iter().all(|&l| l == labels[10]));
        assert_ne!(labels[0], labels[10]);
    }

    #[test]
    fn cpm_restarts_rank_by_cpm_quality_and_split_cliques() {
        // Two K10 blocks, no bridge: CPM at gamma=0.5 must keep each clique whole and
        // separate the blocks (joining two cliques lowers CPM quality).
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

        let labels = leiden(
            &adj,
            &LeidenParams { resolution: 0.5, quality: Quality::Cpm, seed: 0, restarts: 3, min_cluster_size: 0 },
        );
        assert!(labels[..10].iter().all(|&l| l == labels[0]), "labels {labels:?}");
        assert!(labels[10..].iter().all(|&l| l == labels[10]), "labels {labels:?}");
        assert_ne!(labels[0], labels[10]);
    }
    #[test]
    fn relabel_orders_by_size_and_drops_small() {
        let out = relabel_by_size(&[7, 7, 7, 2, 5, 5], 2);
        assert_eq!(out, vec![0, 0, 0, u32::MAX, 1, 1]);
    }
}
