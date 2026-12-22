//! kNN search (exact and HNSW), recall, and graph construction shared by the
//! cellNeighbors / cellWNN / cellCluster subcommands.

use anndists::dist::DistL2;
use anyhow::{bail, Result};
use faer::Mat;
use hnsw_rs::hnsw::Hnsw;
use nalgebra_sparse::csr::CsrMatrix;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::{BTreeSet, BinaryHeap, HashMap, HashSet};

/// Row-major n×k neighbour lists. Self excluded; sorted ascending by distance.
pub struct Knn {
    pub idx: Vec<u32>,
    pub dist: Vec<f32>,
    pub k: usize,
}

impl Knn {
    pub fn n(&self) -> usize {
        if self.k == 0 {
            0
        } else {
            self.idx.len() / self.k
        }
    }

    /// The `k` nearest neighbours of every row (`k <= self.k`); equal to a fresh search with `k`.
    pub fn prefix(&self, k: usize) -> Knn {
        assert!(k <= self.k, "Knn::prefix: {k} > {}", self.k);
        let take = |v: &[u32]| v.chunks(self.k).flat_map(|r| r[..k].iter().copied()).collect();
        Knn { idx: take(&self.idx), dist: self.dist.chunks(self.k).flat_map(|r| r[..k].iter().copied()).collect(), k }
    }
}

/// Heap entry ordered by distance; heap top is the current worst neighbour.
#[derive(PartialEq)]
struct Cand(f32, u32);

impl Eq for Cand {}

impl PartialOrd for Cand {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Cand {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0).then(self.1.cmp(&other.1))
    }
}

fn pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .expect("rayon pool")
}

/// Brute-force euclidean kNN via blocked Gram matrix: ‖a‖²+‖b‖²−2a·b.
pub fn knn_exact(x: &Mat<f32>, k: usize, threads: usize) -> Knn {
    let n = x.nrows();
    let d = x.ncols();
    // Column-major copy: for a fixed query row, a tile of candidates is updated one feature at a
    // time over contiguous memory, so the loop vectorises across candidates. Each candidate still
    // sums its products in feature order, so results match a scalar dot product bit for bit.
    let mut cm = Vec::with_capacity(n * d);
    for c in 0..d {
        cm.extend((0..n).map(|i| x[(i, c)]));
    }
    let norms: Vec<f32> = (0..n).map(|i| (0..d).map(|c| cm[c * n + i] * cm[c * n + i]).sum()).collect();
    const TILE: usize = 512;
    const BLOCK: usize = 1024;
    let blocks: Vec<(Vec<u32>, Vec<f32>)> = pool(threads).install(|| {
        (0..n.div_ceil(BLOCK))
            .into_par_iter()
            .map(|b| {
                let lo = b * BLOCK;
                let hi = (lo + BLOCK).min(n);
                let mut idx = Vec::with_capacity((hi - lo) * k);
                let mut dist = Vec::with_capacity((hi - lo) * k);
                let mut acc = [0f32; TILE];
                let mut xi = vec![0f32; d];
                for i in lo..hi {
                    let mut heap: BinaryHeap<Cand> = BinaryHeap::with_capacity(k + 1);
                    for (c, v) in xi.iter_mut().enumerate() {
                        *v = cm[c * n + i];
                    }
                    for t0 in (0..n).step_by(TILE) {
                        let t1 = (t0 + TILE).min(n);
                        let acc = &mut acc[..t1 - t0];
                        acc.fill(0.0);
                        for (c, &q) in xi.iter().enumerate() {
                            for (a, v) in acc.iter_mut().zip(&cm[c * n + t0..c * n + t1]) {
                                *a += q * v;
                            }
                        }
                        for (j, &dot) in (t0..t1).zip(acc.iter()) {
                            if j == i {
                                continue;
                            }
                            let sq = (norms[i] + norms[j] - 2.0 * dot).max(0.0);
                            if heap.len() < k {
                                heap.push(Cand(sq, j as u32));
                            } else if heap.peek().is_some_and(|top| sq < top.0) {
                                heap.pop();
                                heap.push(Cand(sq, j as u32));
                            }
                        }
                    }
                    for Cand(s, j) in heap.into_sorted_vec() {
                        idx.push(j);
                        dist.push(s.sqrt());
                    }
                }
                (idx, dist)
            })
            .collect()
    });
    let mut idx = Vec::with_capacity(n * k);
    let mut dist = Vec::with_capacity(n * k);
    for (i, d) in blocks {
        idx.extend(i);
        dist.extend(d);
    }
    Knn { idx, dist, k }
}

/// HNSW approximate kNN (L2). Queries k+1 and drops self. Not reproducible: `hnsw_rs` takes no
/// seed and `parallel_insert` is not deterministic across thread schedules, so the graph and the
/// neighbour lists may differ between runs. Exact kNN (`knn_exact`) is reproducible.
pub fn knn_hnsw(
    x: &Mat<f32>,
    k: usize,
    m: usize,
    ef_construction: usize,
    ef_search: usize,
    threads: usize,
) -> Knn {
    let n = x.nrows();
    let d = x.ncols();
    let rows: Vec<Vec<f32>> = (0..n).map(|i| (0..d).map(|c| x[(i, c)]).collect()).collect();
    assert!(rows.iter().all(|r| r.len() == d), "knn_hnsw: every row must have {d} dims");
    let tp = pool(threads);
    let hnsw: Hnsw<f32, DistL2> = Hnsw::new(m, n.max(1), 16, ef_construction, DistL2 {});
    let data: Vec<(&Vec<f32>, usize)> = rows.iter().zip(0..n).collect();
    tp.install(|| hnsw.parallel_insert(&data));
    let per_row: Vec<Vec<(u32, f32)>> = tp.install(|| {
        (0..n)
            .into_par_iter()
            .map(|i| {
                hnsw.search(&rows[i], k + 1, ef_search.max(k + 1))
                    .into_iter()
                    .filter(|nb| nb.d_id != i)
                    .take(k)
                    .map(|nb| (nb.d_id as u32, nb.distance))
                    .collect()
            })
            .collect()
    });
    let mut idx = Vec::with_capacity(n * k);
    let mut dist = Vec::with_capacity(n * k);
    for row in per_row {
        for (j, s) in row {
            idx.push(j);
            dist.push(s);
        }
    }
    Knn { idx, dist, k }
}

/// Mean recall@k of `approx` against `exact`, plus per-cell recall.
pub fn knn_recall(approx: &Knn, exact: &Knn) -> (f64, Vec<f32>) {
    let n = exact.n();
    let k = exact.k;
    let per: Vec<f32> = (0..n)
        .map(|i| {
            let truth: HashSet<u32> = exact.idx[i * k..(i + 1) * k].iter().copied().collect();
            let hit = approx.idx[i * approx.k..i * approx.k + k]
                .iter()
                .filter(|j| truth.contains(j))
                .count();
            hit as f32 / k as f32
        })
        .collect();
    let mean = per.iter().map(|&r| r as f64).sum::<f64>() / n.max(1) as f64;
    (mean, per)
}

/// scanpy `_compute_connectivities_umap` on a self-excluded kNN graph.
pub fn umap_connectivities(knn: &Knn) -> CsrMatrix<f32> {
    let (n, k) = (knn.n(), knn.k);
    let mut idx = Vec::with_capacity(n * (k + 1));
    let mut dist = Vec::with_capacity(n * (k + 1));
    for i in 0..n {
        idx.push(i as u32);
        dist.push(0.0);
        idx.extend_from_slice(&knn.idx[i * k..(i + 1) * k]);
        dist.extend_from_slice(&knn.dist[i * k..(i + 1) * k]);
    }
    umap_fuzzy(n, k + 1, &idx, &dist)
}

/// Port of umap `fuzzy_simplicial_set` on row-major n×k lists sorted by distance.
/// As in umap, column 0 is excluded from the sigma search and entries equal to the row itself are dropped.
pub fn umap_fuzzy(n: usize, k: usize, idx: &[u32], dist: &[f32]) -> CsrMatrix<f32> {
    const SMOOTH_K_TOLERANCE: f32 = 1e-5;
    const MIN_K_DIST_SCALE: f32 = 1e-3;
    let target = (k as f32).log2();

    let mut directed: HashMap<(usize, usize), f32> = HashMap::with_capacity(n * k);
    for i in 0..n {
        let d = &dist[i * k..(i + 1) * k];
        let j = &idx[i * k..(i + 1) * k];
        let rho = d.iter().copied().filter(|&v| v > 0.0).fold(f32::INFINITY, f32::min);
        let rho = if rho.is_finite() { rho } else { 0.0 };

        let psum = |sigma: f32| -> f32 {
            d[1..]
                .iter()
                .map(|&dv| {
                    let diff = dv - rho;
                    if diff <= 0.0 {
                        1.0
                    } else {
                        (-diff / sigma).exp()
                    }
                })
                .sum()
        };

        let (mut lo, mut hi, mut sigma) = (0f32, f32::INFINITY, 1f32);
        for _ in 0..64 {
            let s = psum(sigma);
            if (s - target).abs() < SMOOTH_K_TOLERANCE {
                break;
            }
            if s > target {
                hi = sigma;
                sigma = (lo + hi) / 2.0;
            } else {
                lo = sigma;
                sigma = if hi.is_infinite() { sigma * 2.0 } else { (lo + hi) / 2.0 };
            }
        }
        let mean_d = d.iter().sum::<f32>() / k as f32;
        let sigma = sigma.max(MIN_K_DIST_SCALE * mean_d).max(f32::MIN_POSITIVE);

        for (&c, &dv) in j.iter().zip(d.iter()) {
            if c as usize == i {
                continue;
            }
            let diff = dv - rho;
            let p = if diff <= 0.0 { 1.0 } else { (-diff / sigma).exp() };
            directed.insert((i, c as usize), p);
        }
    }

    // Symmetrize P + Pᵀ − P∘Pᵀ over the union of directed edges.
    let mut keys: BTreeSet<(usize, usize)> = BTreeSet::new();
    for &(i, j) in directed.keys() {
        keys.insert((i, j));
        keys.insert((j, i));
    }
    let mut trip: Vec<(usize, usize, f32)> = Vec::with_capacity(keys.len());
    for (i, j) in keys {
        let pij = directed.get(&(i, j)).copied().unwrap_or(0.0);
        let pji = directed.get(&(j, i)).copied().unwrap_or(0.0);
        let v = pij + pji - pij * pji;
        if v > 0.0 {
            trip.push((i, j, v));
        }
    }
    csr_from_triplets(n, &trip)
}

/// Symmetric binary adjacency (matches snapatac2 leiden `weighted=False`).
pub fn knn_graph_unweighted(knn: &Knn) -> CsrMatrix<f32> {
    let n = knn.n();
    let k = knn.k;
    let mut set: BTreeSet<(usize, usize)> = BTreeSet::new();
    for i in 0..n {
        for &j in &knn.idx[i * k..(i + 1) * k] {
            let j = j as usize;
            if i != j {
                set.insert((i, j));
                set.insert((j, i));
            }
        }
    }
    let trip: Vec<(usize, usize, f32)> = set.into_iter().map(|(i, j)| (i, j, 1.0)).collect();
    csr_from_triplets(n, &trip)
}

/// scanpy `distances` layout: directed kNN, k+1 stored entries per row (self at distance 0, then
/// neighbours ascending by euclidean distance). Rows keep this distance order, so column indices
/// are NOT sorted (same as scanpy; scipy reports `has_sorted_indices == False`). Returns raw CSR
/// parts `(offsets, cols, vals)`; they do not fit `CsrMatrix`, which needs sorted columns.
pub fn knn_distances(knn: &Knn) -> (Vec<usize>, Vec<usize>, Vec<f32>) {
    let (n, k) = (knn.n(), knn.k);
    let mut offsets = Vec::with_capacity(n + 1);
    let mut cols = Vec::with_capacity(n * (k + 1));
    let mut vals = Vec::with_capacity(n * (k + 1));
    offsets.push(0);
    for i in 0..n {
        cols.push(i);
        vals.push(0.0);
        for c in 0..k {
            cols.push(knn.idx[i * k + c] as usize);
            vals.push(knn.dist[i * k + c]);
        }
        offsets.push(cols.len());
    }
    (offsets, cols, vals)
}

/// Build CSR from (row, col, value) triplets sorted by (row, col).
fn csr_from_triplets(n: usize, trip: &[(usize, usize, f32)]) -> CsrMatrix<f32> {
    let mut offsets = vec![0usize; n + 1];
    for &(i, _, _) in trip {
        offsets[i + 1] += 1;
    }
    for i in 0..n {
        offsets[i + 1] += offsets[i];
    }
    let cols: Vec<usize> = trip.iter().map(|t| t.1).collect();
    let vals: Vec<f32> = trip.iter().map(|t| t.2).collect();
    CsrMatrix::try_from_csr_data(n, n, offsets, cols, vals).expect("valid CSR")
}

/// `-k` value of cellNeighbors / cellWNN: a count, or `auto`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum KSpec {
    Fixed(usize),
    Auto,
}

/// Parse `-k`: a positive integer or `auto`.
pub fn parse_k(s: &str) -> Result<KSpec> {
    if s.eq_ignore_ascii_case("auto") {
        return Ok(KSpec::Auto);
    }
    match s.parse::<usize>() {
        Ok(k) if k >= 1 => Ok(KSpec::Fixed(k)),
        _ => bail!("-k must be a positive integer or 'auto', got '{s}'"),
    }
}

/// `-k auto`: Scrublet's rule k0 = round(0.5 sqrt(n_cells)) non-self neighbours (the same k0 as
/// `cellDoublet --n-neighbors auto`), at least 5 and at most `n_cells - 1`.
pub fn auto_k(n_cells: usize) -> usize {
    crate::doublet::default_n_neighbors(n_cells).max(5).min(n_cells.saturating_sub(1)).max(1)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pts(rows: &[[f32; 2]]) -> Mat<f32> {
        Mat::from_fn(rows.len(), 2, |i, j| rows[i][j])
    }

    #[test]
    fn prefix_equals_a_fresh_search() {
        let x = Mat::from_fn(40, 3, |i, j| ((i * 7 + j * 13) % 17) as f32 + 0.01 * (i * j) as f32);
        let (big, small) = (knn_exact(&x, 10, 2), knn_exact(&x, 4, 2));
        let p = big.prefix(4);
        assert_eq!((p.k, &p.idx, &p.dist), (4, &small.idx, &small.dist));
    }

    #[test]
    fn exact_knn_six_points() {
        // Row 0 (0,0): [1,3]; row 1 (1,0): [0,2]; row 2 (3,0): [1,0]; row 5 (10,11): [4,2].
        let x = pts(&[[0.0, 0.0], [1.0, 0.0], [3.0, 0.0], [0.0, 2.0], [10.0, 10.0], [10.0, 11.0]]);
        let knn = knn_exact(&x, 2, 1);
        assert_eq!(&knn.idx[0..2], &[1, 3]);
        assert_eq!(&knn.idx[2..4], &[0, 2]);
        assert_eq!(&knn.idx[4..6], &[1, 0]);
        assert_eq!(&knn.idx[10..12], &[4, 2]);
        assert!((knn.dist[0] - 1.0).abs() < 1e-5);
        assert!((knn.dist[1] - 2.0).abs() < 1e-5);
    }

    #[test]
    fn hnsw_recall_and_plain_l2_distances() {
        use rand::{Rng, SeedableRng};
        use rand_chacha::ChaCha8Rng;
        let mut rng = ChaCha8Rng::seed_from_u64(0);
        let (n, d) = (2000, 30);
        let x = Mat::from_fn(n, d, |_, _| rng.random::<f32>());
        let exact = knn_exact(&x, 15, 4);
        let approx = knn_hnsw(&x, 15, 16, 200, 64, 4);
        let (recall, per) = knn_recall(&approx, &exact);
        assert!(recall >= 0.99, "recall {recall}");
        assert_eq!(per.len(), n);
        let i = 7;
        let j = approx.idx[i * 15] as usize;
        let l2: f32 = (0..d).map(|c| (x[(i, c)] - x[(j, c)]).powi(2)).sum::<f32>().sqrt();
        assert!((approx.dist[i * 15] - l2).abs() < 1e-3, "hnsw {} vs l2 {}", approx.dist[i * 15], l2);
    }

    #[test]
    fn umap_connectivities_symmetric_and_bounded() {
        let x = pts(&[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [5.0, 5.0], [5.0, 6.0], [6.0, 5.0]]);
        let knn = knn_exact(&x, 3, 1);
        let g = umap_connectivities(&knn);
        let dense = |r: usize, c: usize| -> f32 {
            let row = g.row(r);
            row.col_indices()
                .iter()
                .zip(row.values())
                .find(|(cc, _)| **cc == c)
                .map(|(_, v)| *v)
                .unwrap_or(0.0)
        };
        for r in 0..7 {
            for c in 0..7 {
                assert!((dense(r, c) - dense(c, r)).abs() < 1e-6, "asym {r},{c}");
                let v = dense(r, c);
                assert!((0.0..=1.0 + 1e-6).contains(&v), "out of range {v}");
            }
        }
    }

    #[test]
    fn umap_equidistant_neighbours_get_equal_weights() {
        let knn = Knn {
            idx: vec![1, 2, 3, 0, 2, 3, 0, 1, 3, 0, 1, 2],
            dist: vec![1.0; 12],
            k: 3,
        };
        let g = umap_connectivities(&knn);
        let row = g.row(0);
        let vals: Vec<f32> = row.values().to_vec();
        assert_eq!(vals.len(), 3);
        assert!((vals[0] - vals[1]).abs() < 1e-6 && (vals[1] - vals[2]).abs() < 1e-6);
    }

    #[test]
    fn unweighted_graph_is_symmetric_binary() {
        let knn = Knn { idx: vec![1, 2, 0, 2, 0, 1], dist: vec![1.0; 6], k: 2 };
        let g = knn_graph_unweighted(&knn);
        assert_eq!(g.nnz(), 6);
        assert!(g.values().iter().all(|&v| v == 1.0));
    }

    #[test]
    fn knn_distances_keeps_distance_order_self_first() {
        let x = pts(&[[0.0, 0.0], [1.0, 0.0], [3.0, 0.0], [0.0, 2.0]]);
        let knn = knn_exact(&x, 2, 1);
        let (off, cols, vals) = knn_distances(&knn);
        assert_eq!(off, vec![0, 3, 6, 9, 12]);
        // row 0: self, then 1 (d=1), then 3 (d=2): ascending distance, columns unsorted
        assert_eq!(&cols[0..3], &[0, 1, 3]);
        assert_eq!(&vals[0..3], &[0.0, 1.0, 2.0]);
        // row 3: self first, then ascending distance
        assert_eq!(cols[9], 3);
        assert!(vals[9..12].windows(2).all(|w| w[0] <= w[1]));
        // row 2 directed: {1 (d=2), 0 (d=3)}, so column 0 comes after column 1
        assert_eq!(&cols[6..9], &[2, 1, 0]);
    }

    #[test]
    fn parse_k_accepts_count_and_auto() {
        assert_eq!(parse_k("15").unwrap(), KSpec::Fixed(15));
        assert_eq!(parse_k("auto").unwrap(), KSpec::Auto);
        assert_eq!(parse_k("AUTO").unwrap(), KSpec::Auto);
        assert!(parse_k("0").is_err() && parse_k("-3").is_err() && parse_k("x").is_err());
    }

    #[test]
    fn auto_k_is_scrublet_rule_clamped() {
        assert_eq!(auto_k(10_000), 50);
        assert_eq!(auto_k(69_249), 132); // round(0.5 * 263.15)
        assert_eq!(auto_k(100), 5); // rule gives 5
        assert_eq!(auto_k(40), 5); // rule gives 3, floor 5
        assert_eq!(auto_k(4), 3); // cannot exceed n - 1
    }
}
