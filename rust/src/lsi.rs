//! Latent semantic indexing (TF-IDF + truncated SVD) of a sparse cells x features count matrix, with
//! projection of new rows. Used by `cellDoublet-atac-rs` to place simulated doublets in the space of the
//! observed cells.
//!
//! Row transform (Signac-style): `v_j = ln(1 + x_j / sum(x) * idf_j * 1e4)` over the selected features,
//! `idf_j = ln(1 + N / df_j)` from the fitted cells, then L2 normalisation (removes depth). The SVD is
//! uncentred and randomised (subspace iteration on the sparse matrix); the first component, which
//! carries the mean profile, is dropped (ArchR `dimsToUse = 2:n`).

use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

const TF_SCALE: f64 = 1e4;
const OVERSAMPLE: usize = 10;
const POWER_ITERS: usize = 6;

pub struct Lsi {
    /// Selected features (original column indices), ascending.
    pub features: Vec<usize>,
    col_of: Vec<u32>,
    idf: Vec<f64>,
    /// Feature loadings, `n_features x n_comps`.
    pub components: Mat<f64>,
    /// Scores of the fitted rows, `n_fit x n_comps`.
    pub scores: Mat<f64>,
}

struct Sp {
    n: usize,
    f: usize,
    indptr: Vec<usize>,
    indices: Vec<u32>,
    data: Vec<f64>,
}

impl Sp {
    /// `self * q`, `q` is `f x l` row-major; result `n x l` row-major.
    fn mul(&self, q: &[f64], l: usize) -> Vec<f64> {
        let mut out = vec![0f64; self.n * l];
        out.par_chunks_mut(l).enumerate().for_each(|(i, o)| {
            for p in self.indptr[i]..self.indptr[i + 1] {
                let v = self.data[p];
                let row = &q[self.indices[p] as usize * l..][..l];
                for (a, b) in o.iter_mut().zip(row) {
                    *a += v * b;
                }
            }
        });
        out
    }

    /// `self' * y`, `y` is `n x l` row-major; result `f x l` row-major.
    fn tmul(&self, y: &[f64], l: usize) -> Vec<f64> {
        let chunk = self.n.div_ceil(rayon::current_num_threads().max(1)).max(1);
        let starts: Vec<usize> = (0..self.n).step_by(chunk).collect();
        // Fixed chunk boundaries and an ordered reduction: deterministic for a given thread count.
        let parts: Vec<Vec<f64>> = starts
            .par_iter()
            .map(|&s| {
                let mut acc = vec![0f64; self.f * l];
                for i in s..(s + chunk).min(self.n) {
                    let yi = &y[i * l..][..l];
                    for p in self.indptr[i]..self.indptr[i + 1] {
                        let v = self.data[p];
                        let row = &mut acc[self.indices[p] as usize * l..][..l];
                        for (a, b) in row.iter_mut().zip(yi) {
                            *a += v * b;
                        }
                    }
                }
                acc
            })
            .collect();
        let mut out = vec![0f64; self.f * l];
        for part in parts {
            for (a, b) in out.iter_mut().zip(&part) {
                *a += b;
            }
        }
        out
    }
}

/// Thin Q of a row-major `rows x l` matrix, row-major.
fn orth(a: &[f64], rows: usize, l: usize) -> Vec<f64> {
    let m = Mat::<f64>::from_fn(rows, l, |i, j| a[i * l + j]);
    let q = m.qr().compute_thin_Q();
    let mut out = vec![0f64; rows * l];
    for i in 0..rows {
        for j in 0..l {
            out[i * l + j] = q[(i, j)];
        }
    }
    out
}

/// TF-IDF value and L2 normalisation of a row given as `(selected feature, count)` pairs, in place.
fn transform(entries: &mut [(u32, f64)], idf: &[f64]) {
    let sum: f64 = entries.iter().map(|e| e.1).sum();
    if sum <= 0.0 {
        return;
    }
    let mut n2 = 0.0;
    for e in entries.iter_mut() {
        e.1 = (1.0 + e.1 / sum * idf[e.0 as usize] * TF_SCALE).ln();
        n2 += e.1 * e.1;
    }
    let norm = n2.sqrt();
    if norm > 0.0 {
        for e in entries.iter_mut() {
            e.1 /= norm;
        }
    }
}

impl Lsi {
    /// Fit on `rows` of `counts` restricted to `features` (ascending). Keeps `n_comps` components after
    /// dropping the first.
    pub fn fit(counts: &CsrMatrix<f32>, rows: &[usize], features: &[usize], n_comps: usize, seed: u64) -> Lsi {
        let (n, f) = (rows.len(), features.len());
        assert!(n_comps >= 1 && n_comps + 1 < n.min(f), "n_comps + 1 must be below min(n_cells, n_features)");
        let mut col_of = vec![u32::MAX; counts.ncols()];
        for (new, &old) in features.iter().enumerate() {
            col_of[old] = new as u32;
        }
        let mut df = vec![0usize; f];
        let raw: Vec<Vec<(u32, f64)>> = rows
            .par_iter()
            .map(|&c| {
                let row = counts.row(c);
                let mut e: Vec<(u32, f64)> = row
                    .col_indices()
                    .iter()
                    .zip(row.values())
                    .filter(|(&t, &v)| col_of[t] != u32::MAX && v > 0.0)
                    .map(|(&t, &v)| (col_of[t], v as f64))
                    .collect();
                e.sort_by_key(|x| x.0);
                e
            })
            .collect();
        for r in &raw {
            for &(j, _) in r {
                df[j as usize] += 1;
            }
        }
        let idf: Vec<f64> = df.iter().map(|&d| (1.0 + n as f64 / d.max(1) as f64).ln()).collect();

        let mut indptr = vec![0usize];
        let mut indices = Vec::new();
        let mut data = Vec::new();
        let mut raw = raw;
        raw.par_iter_mut().for_each(|r| transform(r, &idf));
        for r in &raw {
            for &(j, v) in r {
                indices.push(j);
                data.push(v);
            }
            indptr.push(indices.len());
        }
        drop(raw);
        let x = Sp { n, f, indptr, indices, data };

        let l = (n_comps + 1 + OVERSAMPLE).min(n.min(f));
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let omega: Vec<f64> = (0..f * l).map(|_| rng.random::<f64>() - 0.5).collect();
        let mut q = orth(&x.mul(&omega, l), n, l);
        for _ in 0..POWER_ITERS {
            let z = orth(&x.tmul(&q, l), f, l);
            q = orth(&x.mul(&z, l), n, l);
        }
        // X ~ Q Q' X; B' = X' Q (f x l) = U S V', so X ~ (Q V) S U'.
        let bt = x.tmul(&q, l);
        let bt = Mat::<f64>::from_fn(f, l, |i, j| bt[i * l + j]);
        let svd = bt.thin_svd().expect("svd");
        let u = svd.U();
        let components = Mat::<f64>::from_fn(f, n_comps, |i, c| u[(i, c + 1)]);
        // Observed scores are the same projection `x . U` that new rows get, so observed and simulated
        // cells live in one space even where the randomised basis is not fully converged.
        let flat: Vec<f64> = (0..f * n_comps).map(|p| components[(p / n_comps, p % n_comps)]).collect();
        let sc = x.mul(&flat, n_comps);
        let scores = Mat::<f64>::from_fn(n, n_comps, |i, c| sc[i * n_comps + c]);
        Lsi { features: features.to_vec(), col_of, idf, components, scores }
    }

    /// Project a raw count row given as `(original column, count)` pairs (any order, repeats summed).
    pub fn project(&self, entries: &[(usize, f32)]) -> Vec<f64> {
        let mut e: Vec<(u32, f64)> = entries
            .iter()
            .filter(|&&(t, v)| self.col_of[t] != u32::MAX && v > 0.0)
            .map(|&(t, v)| (self.col_of[t], v as f64))
            .collect();
        e.sort_by_key(|x| x.0);
        let mut merged: Vec<(u32, f64)> = Vec::with_capacity(e.len());
        for (j, v) in e {
            match merged.last_mut() {
                Some(last) if last.0 == j => last.1 += v,
                _ => merged.push((j, v)),
            }
        }
        transform(&mut merged, &self.idf);
        let k = self.components.ncols();
        let mut out = vec![0f64; k];
        for (j, v) in merged {
            for c in 0..k {
                out[c] += v * self.components[(j as usize, c)];
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two accessibility profiles over 120 features with per-cell depth variation.
    fn toy() -> CsrMatrix<f32> {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let (n, f) = (160usize, 120usize);
        let mut off = vec![0usize];
        let mut cols = Vec::new();
        let mut vals = Vec::new();
        for i in 0..n {
            let depth = 20 + (i % 5) * 15;
            let (lo, hi) = if i % 2 == 0 { (0, 60) } else { (60, 120) };
            let mut row = std::collections::BTreeMap::new();
            for _ in 0..depth {
                let j = if rng.random::<f64>() < 0.85 { rng.random_range(lo..hi) } else { rng.random_range(0..f) };
                *row.entry(j as u32).or_insert(0f32) += 1.0;
            }
            for (j, v) in row {
                cols.push(j as usize);
                vals.push(v);
            }
            off.push(cols.len());
        }
        CsrMatrix::try_from_csr_data(n, f, off, cols, vals).unwrap()
    }

    #[test]
    fn projection_of_a_fitted_row_matches_its_score() {
        let m = toy();
        let rows: Vec<usize> = (0..m.nrows()).collect();
        let feats: Vec<usize> = (0..m.ncols()).collect();
        let lsi = Lsi::fit(&m, &rows, &feats, 2, 1);
        let mut worst = 0f64;
        for i in 0..m.nrows() {
            let r = m.row(i);
            let e: Vec<(usize, f32)> = r.col_indices().iter().copied().zip(r.values().iter().copied()).collect();
            let p = lsi.project(&e);
            for c in 0..2 {
                worst = worst.max((p[c] - lsi.scores[(i, c)]).abs());
            }
        }
        assert!(worst < 1e-3, "max |projection - score| = {worst}");
    }

    #[test]
    fn fit_is_identical_for_a_seed_and_differs_across_seeds() {
        let m = toy();
        let rows: Vec<usize> = (0..m.nrows()).collect();
        let feats: Vec<usize> = (0..m.ncols()).collect();
        let same = |a: &Lsi, b: &Lsi| (0..m.nrows()).all(|i| (0..2).all(|c| a.scores[(i, c)] == b.scores[(i, c)]));
        let a = Lsi::fit(&m, &rows, &feats, 2, 1);
        assert!(same(&a, &Lsi::fit(&m, &rows, &feats, 2, 1)), "same seed must give identical scores");
        assert!(!same(&a, &Lsi::fit(&m, &rows, &feats, 2, 2)), "seeds 1 and 2 gave identical scores");
    }

    #[test]
    fn first_kept_component_separates_the_two_profiles() {
        let m = toy();
        let rows: Vec<usize> = (0..m.nrows()).collect();
        let feats: Vec<usize> = (0..m.ncols()).collect();
        let lsi = Lsi::fit(&m, &rows, &feats, 2, 1);
        let mean = |par: usize| (0..m.nrows()).filter(|i| i % 2 == par).map(|i| lsi.scores[(i, 0)]).sum::<f64>() / 80.0;
        let (a, b) = (mean(0), mean(1));
        assert!((a - b).abs() > 0.3, "population means {a} vs {b}");
    }
}
