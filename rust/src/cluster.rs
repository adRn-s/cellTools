//! Leiden community detection on a symmetric CSR graph via `single-clustering`.
//!
//! Every run is repeated `restarts` times with seeds `mix(seed, 0..restarts)` (SplitMix64, see `seed.rs`); the
//! labelling with the highest modularity wins (ties go to the lowest seed).

use nalgebra_sparse::csr::CsrMatrix;
use rayon::prelude::*;
use serde_json::{json, Value};
use single_clustering::community_search::leiden::{
    leiden as run_leiden, modularity, Cpm, LeidenConfig, Objective, ObjectiveKind, Partition,
};
use single_clustering::network::CSRNetwork;
use crate::seed::mix;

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
                seed: Some(mix(p.seed, r)),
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

/// One grid point of `--resolution auto`: seed-to-seed behaviour of single Leiden runs.
#[derive(Clone, Debug)]
pub struct AutoRow {
    pub resolution: f64,
    pub n_clusters_mean: f64,
    pub n_clusters_sd: f64,
    /// Mean and minimum ARI over all pairs of the seeded runs.
    pub ari_mean: f64,
    pub ari_min: f64,
    /// Mean modularity (gamma = 1) of the seeded runs.
    pub modularity: f64,
}

/// Label-free choice of the Leiden resolution.
///
/// At each grid resolution, `n_seeds` single Leiden runs (seeds `mix(seed, 0..n_seeds)`) are
/// compared pairwise by ARI. Walking up from the lowest resolution, the choice is the last
/// grid point before the mean ARI first drops below `min_ari`: the finest resolution whose
/// clustering is still reproducible. If even the lowest resolution is below `min_ari`, the
/// grid point with the highest mean ARI wins; equal ARI (within 1e-9) goes to the higher
/// modularity. Returns the table and the index of the chosen row.
pub fn auto_resolution(
    adj: &CsrMatrix<f32>,
    grid: &[f64],
    n_seeds: usize,
    min_ari: f64,
    p: &LeidenParams,
) -> Result<(Vec<AutoRow>, usize), anyhow::Error> {
    anyhow::ensure!(!grid.is_empty(), "empty resolution grid");
    anyhow::ensure!(n_seeds >= 2, "--auto-seeds must be >= 2 (stability needs two runs)");
    let all: Vec<usize> = (0..adj.nrows()).collect();
    let graph = build_graph(adj, &all)?;
    let jobs: Vec<(usize, u64)> = (0..grid.len()).flat_map(|g| (0..n_seeds as u64).map(move |s| (g, s))).collect();
    let runs: Vec<Vec<u32>> = jobs
        .par_iter()
        .map(|&(g, s)| {
            let q = LeidenParams { resolution: grid[g], restarts: 1, seed: mix(p.seed, s), ..*p };
            best_labels(&graph, &q).map(|l| relabel_by_size(&l, p.min_cluster_size))
        })
        .collect::<Result<_, _>>()?;
    let mut rows = Vec::with_capacity(grid.len());
    for (g, &res) in grid.iter().enumerate() {
        let labs = &runs[g * n_seeds..(g + 1) * n_seeds];
        let ncs: Vec<f64> = labs.iter().map(|l| n_clusters_of(l) as f64).collect();
        let mean = ncs.iter().sum::<f64>() / ncs.len() as f64;
        let sd = (ncs.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / ncs.len() as f64).sqrt();
        let as_usize = |l: &Vec<u32>| l.iter().map(|&x| x as usize).collect::<Vec<usize>>();
        let us: Vec<Vec<usize>> = labs.iter().map(as_usize).collect();
        let mut aris = Vec::new();
        for i in 0..us.len() {
            for j in i + 1..us.len() {
                aris.push(crate::metrics::ari(&us[i], &us[j]));
            }
        }
        let modq = labs.iter().map(|l| crate::metrics::modularity(adj, l)).sum::<f64>() / labs.len() as f64;
        rows.push(AutoRow {
            resolution: res,
            n_clusters_mean: mean,
            n_clusters_sd: sd,
            ari_mean: aris.iter().sum::<f64>() / aris.len() as f64,
            ari_min: aris.iter().cloned().fold(f64::INFINITY, f64::min),
            modularity: modq,
        });
    }
    Ok((rows.clone(), pick_auto(&rows, min_ari)))
}

/// Selection rule of `auto_resolution`, split out so it can be tested without a graph.
pub fn pick_auto(rows: &[AutoRow], min_ari: f64) -> usize {
    if rows[0].ari_mean >= min_ari {
        let first_bad = rows.iter().position(|r| r.ari_mean < min_ari).unwrap_or(rows.len());
        return first_bad - 1;
    }
    let mut best = 0;
    for (i, r) in rows.iter().enumerate() {
        let b = &rows[best];
        if r.ari_mean > b.ari_mean + 1e-9 || ((r.ari_mean - b.ari_mean).abs() <= 1e-9 && r.modularity > b.modularity) {
            best = i;
        }
    }
    best
}

fn n_clusters_of(labels: &[u32]) -> usize {
    labels.iter().filter(|&&l| l != u32::MAX).map(|&l| l as usize).max().map_or(0, |m| m + 1)
}

/// Grid `min..=max` in `step` increments (same walk as the sweep mode).
pub fn resolution_grid(min_res: f64, max_res: f64, step: f64) -> Vec<f64> {
    let mut g = Vec::new();
    let mut i = 0usize;
    loop {
        let r = min_res + step * i as f64;
        if r > max_res + 1e-9 {
            break;
        }
        g.push((r * 1e9).round() / 1e9);
        i += 1;
    }
    g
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
    fn restart_seeds_of_base_seeds_0_and_1_are_disjoint() {
        let s0: std::collections::HashSet<u64> = (0..10u64).map(|r| mix(0, r)).collect();
        let s1: std::collections::HashSet<u64> = (0..10u64).map(|r| mix(1, r)).collect();
        assert_eq!(s0.len(), 10);
        assert!(s0.is_disjoint(&s1));
    }

    fn row(res: f64, ari: f64, modq: f64) -> AutoRow {
        AutoRow { resolution: res, n_clusters_mean: 0.0, n_clusters_sd: 0.0, ari_mean: ari, ari_min: ari, modularity: modq }
    }

    #[test]
    fn pick_auto_takes_last_stable_before_first_drop() {
        let rows = vec![row(0.2, 1.0, 0.1), row(0.4, 0.95, 0.2), row(0.6, 0.91, 0.3), row(0.8, 0.7, 0.4), row(1.0, 0.95, 0.5)];
        // 1.0 is stable again but only the first crossing counts.
        assert_eq!(pick_auto(&rows, 0.9), 2);
    }

    #[test]
    fn pick_auto_all_stable_takes_top_and_none_stable_takes_best_ari_then_modularity() {
        let all = vec![row(0.5, 0.99, 0.1), row(1.0, 0.98, 0.2)];
        assert_eq!(pick_auto(&all, 0.9), 1);
        let none = vec![row(0.5, 0.6, 0.1), row(1.0, 0.8, 0.2), row(1.5, 0.8, 0.3), row(2.0, 0.5, 0.9)];
        assert_eq!(pick_auto(&none, 0.9), 2);
    }

    #[test]
    fn grid_matches_sweep_walk() {
        assert_eq!(resolution_grid(0.2, 1.0, 0.2), vec![0.2, 0.4, 0.6, 0.8, 1.0]);
    }

    #[test]
    fn auto_resolution_is_deterministic_and_reports_each_grid_point() {
        // Ring of 6 cliques of 8 joined in a cycle by single edges.
        let (k, m) = (6usize, 8usize);
        let n = k * m;
        let mut trip: Vec<(usize, usize, f32)> = Vec::new();
        for b in 0..k {
            for i in 0..m {
                for j in 0..m {
                    if i != j {
                        trip.push((b * m + i, b * m + j, 1.0));
                    }
                }
            }
            let (u, v) = (b * m, ((b + 1) % k) * m + 1);
            trip.push((u, v, 1.0));
            trip.push((v, u, 1.0));
        }
        trip.sort_by_key(|t| (t.0, t.1));
        let mut offsets = vec![0usize; n + 1];
        for t in &trip {
            offsets[t.0 + 1] += 1;
        }
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }
        let adj = CsrMatrix::try_from_csr_data(n, n, offsets, trip.iter().map(|t| t.1).collect(), trip.iter().map(|t| t.2).collect()).unwrap();
        let p = LeidenParams { resolution: 1.0, quality: Quality::Modularity, seed: 0, restarts: 1, min_cluster_size: 0 };
        let grid = resolution_grid(0.5, 1.5, 0.5);
        let (rows, i1) = auto_resolution(&adj, &grid, 4, 0.9, &p).unwrap();
        let (rows2, i2) = auto_resolution(&adj, &grid, 4, 0.9, &p).unwrap();
        assert_eq!(rows.len(), 3);
        assert_eq!(i1, i2);
        assert_eq!(rows[i1].ari_mean, rows2[i2].ari_mean);
        // Cliques are unambiguous: all seeds agree at every grid point.
        assert!(rows.iter().all(|r| r.ari_mean > 0.99), "{rows:?}");
        assert!(auto_resolution(&adj, &grid, 1, 0.9, &p).is_err());
        // One-resolution grids (what the seeded sweep calls) give the same row as the full grid.
        for (g, r) in grid.iter().zip(&rows) {
            let (one, _) = auto_resolution(&adj, &[*g], 4, 1.0, &p).unwrap();
            assert_eq!(one[0].ari_mean, r.ari_mean);
            assert_eq!(one[0].n_clusters_mean, r.n_clusters_mean);
            assert!((0.0..=1.0).contains(&one[0].ari_min));
        }
    }

    #[test]
    fn relabel_orders_by_size_and_drops_small() {
        let out = relabel_by_size(&[7, 7, 7, 2, 5, 5], 2);
        assert_eq!(out, vec![0, 0, 0, u32::MAX, 1, 1]);
    }
}
