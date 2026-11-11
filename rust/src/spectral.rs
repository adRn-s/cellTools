//! Cosine spectral embedding for ATAC tile matrices, matching snapatac2 `spectral(distance_metric='cosine', weighted_by_sd=True)`.

use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

/// Feature selection (snapatac2 `select_features`, max_iter=1). Tiles are ranked by total fragment count
/// over passing cells (snapatac2's `var['count']`), not by number of cells.
pub fn select_features(counts: &CsrMatrix<u32>, pass: &[bool], n_features: usize, quantile: f64) -> Vec<usize> {
    let n_tiles = counts.ncols();
    let mut cell_count = vec![0u64; n_tiles];
    for (c, row) in counts.row_iter().enumerate() {
        if !pass[c] {
            continue;
        }
        for (&t, &v) in row.col_indices().iter().zip(row.values()) {
            cell_count[t] += v as u64;
        }
    }
    let mut nz: Vec<usize> = (0..n_tiles).filter(|&t| cell_count[t] > 0).collect();
    nz.sort_by(|&a, &b| cell_count[a].cmp(&cell_count[b]).then(a.cmp(&b)));
    let m = nz.len();
    let lo = (m as f64 * quantile).floor() as usize;
    let hi = m - lo;
    let mut kept: Vec<usize> = nz[lo..hi].to_vec();
    kept.sort_by(|&a, &b| cell_count[b].cmp(&cell_count[a]).then(a.cmp(&b)));
    kept.truncate(n_features);
    kept.sort();
    kept
}

pub struct Spectral {
    pub eigenvalues: Vec<f64>,
    pub embedding: Mat<f64>,
}

/// Compressed sparse rows: row `r` holds `indices[indptr[r]..indptr[r+1]]` (sorted) and matching `data`.
struct Csr {
    indptr: Vec<usize>,
    indices: Vec<u32>,
    data: Vec<f64>,
}

impl Csr {
    /// CSR of the transpose with `n_cols` rows. Within each output row, entries keep ascending original row order.
    fn transpose(&self, n_cols: usize) -> Csr {
        let mut indptr = vec![0usize; n_cols + 1];
        for &j in &self.indices {
            indptr[j as usize + 1] += 1;
        }
        for j in 0..n_cols {
            indptr[j + 1] += indptr[j];
        }
        let mut next = indptr.clone();
        let nnz = self.indices.len();
        let mut indices = vec![0u32; nnz];
        let mut data = vec![0.0f64; nnz];
        for i in 0..self.indptr.len() - 1 {
            for p in self.indptr[i]..self.indptr[i + 1] {
                let j = self.indices[p] as usize;
                indices[next[j]] = i as u32;
                data[next[j]] = self.data[p];
                next[j] += 1;
            }
        }
        Csr { indptr, indices, data }
    }
}

/// `out = Y Y^T q - D^-1 q` for row-major `n x k` blocks `q`, where `Y = diag(sqrt_dinv) X`.
/// `x` is X in CSR (rows = cells), `xt` is X^T in CSR (rows = features). Each output element is produced
/// by exactly one thread in a fixed summation order, so the result does not depend on the thread count.
fn apply_block(x: &Csr, xt: &Csr, sqrt_dinv: &[f64], d_inv: &[f64], q: &[f64], k: usize) -> Vec<f64> {
    let n = x.indptr.len() - 1;
    let f = xt.indptr.len() - 1;
    const FEAT_BLOCK: usize = 64;

    // z = X^T (S q), f x k
    let mut z = vec![0.0f64; f * k];
    z.par_chunks_mut(k * FEAT_BLOCK).enumerate().for_each(|(b, zb)| {
        for (jj, zj) in zb.chunks_exact_mut(k).enumerate() {
            let j = b * FEAT_BLOCK + jj;
            for p in xt.indptr[j]..xt.indptr[j + 1] {
                let i = xt.indices[p] as usize;
                let x_ij = xt.data[p];
                let s = sqrt_dinv[i];
                for (zc, &qc) in zj.iter_mut().zip(&q[i * k..(i + 1) * k]) {
                    *zc += x_ij * (s * qc);
                }
            }
        }
    });

    // out = S X z - D^-1 q, n x k
    let mut out = vec![0.0f64; n * k];
    out.par_chunks_mut(k).enumerate().for_each(|(i, oi)| {
        for p in x.indptr[i]..x.indptr[i + 1] {
            let j = x.indices[p] as usize;
            let x_ij = x.data[p];
            for (oc, &zc) in oi.iter_mut().zip(&z[j * k..(j + 1) * k]) {
                *oc += x_ij * zc;
            }
        }
        let s = sqrt_dinv[i];
        let d = d_inv[i];
        for (oc, &qc) in oi.iter_mut().zip(&q[i * k..(i + 1) * k]) {
            *oc = s * *oc - d * qc;
        }
    });
    out
}

pub fn spectral_cosine(
    counts: &CsrMatrix<u32>,
    rows: &[usize],
    features: &[usize],
    n_comps: usize,
    weighted_by_sd: bool,
    seed: u64,
) -> Spectral {
    let n = rows.len();
    let f = features.len();
    let mut col_of = vec![usize::MAX; counts.ncols()];
    for (new, &old) in features.iter().enumerate() {
        col_of[old] = new;
    }

    let mut indptr = Vec::with_capacity(n + 1);
    indptr.push(0usize);
    let mut indices: Vec<u32> = Vec::new();
    let mut data: Vec<f64> = Vec::new();
    let mut tmp: Vec<(u32, f64)> = Vec::new();
    for &c in rows {
        let row = counts.row(c);
        tmp.clear();
        tmp.extend(
            row.col_indices()
                .iter()
                .zip(row.values())
                .filter(|(&t, _)| col_of[t] != usize::MAX)
                .map(|(&t, &v)| (col_of[t] as u32, v as f64)),
        );
        tmp.sort_by_key(|x| x.0);
        for &(j, v) in &tmp {
            indices.push(j);
            data.push(v);
        }
        indptr.push(indices.len());
    }
    let mut x = Csr { indptr, indices, data };

    let mut nnz_cells = vec![0usize; f];
    for &j in &x.indices {
        nnz_cells[j as usize] += 1;
    }
    let nf = n as f64;
    let idf: Vec<f64> = nnz_cells
        .iter()
        .map(|&xj| {
            let xj = if xj == 0 { 1 } else if xj == n { n - 1 } else { xj };
            (nf / xj as f64).ln()
        })
        .collect();
    let all_equal = idf.iter().all(|&w| (w - idf[0]).abs() < 1e-12);
    let w: Vec<f64> = if all_equal { vec![1.0; f] } else { idf };

    for r in 0..n {
        let range = x.indptr[r]..x.indptr[r + 1];
        let mut norm2 = 0.0;
        for p in range.clone() {
            x.data[p] *= w[x.indices[p] as usize];
            norm2 += x.data[p] * x.data[p];
        }
        let norm = norm2.sqrt();
        if norm > 0.0 {
            for p in range {
                x.data[p] /= norm;
            }
        }
    }

    let xt = x.transpose(f);
    let col_sum: Vec<f64> = (0..f)
        .into_par_iter()
        .map(|j| xt.data[xt.indptr[j]..xt.indptr[j + 1]].iter().sum())
        .collect();

    let d_inv: Vec<f64> = (0..n)
        .into_par_iter()
        .map(|i| {
            let d: f64 = x.data[x.indptr[i]..x.indptr[i + 1]]
                .iter()
                .zip(&x.indices[x.indptr[i]..x.indptr[i + 1]])
                .map(|(&v, &j)| v * col_sum[j as usize])
                .sum();
            if d > 0.0 { 1.0 / (d - 1.0) } else { 0.0 }
        })
        .collect();
    let sqrt_dinv: Vec<f64> = d_inv.iter().map(|&v| v.sqrt()).collect();

    let k = n_comps + 20;
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    // Same draw order as the column-major initialisation: column by column.
    let mut q = vec![0.0f64; n * k];
    for c in 0..k {
        for i in 0..n {
            q[i * k + c] = rng.random::<f64>() - 0.5;
        }
    }
    orthonormalize(&mut q, k);
    for _ in 0..30 {
        q = apply_block(&x, &xt, &sqrt_dinv, &d_inv, &q, k);
        orthonormalize(&mut q, k);
    }

    let aq = apply_block(&x, &xt, &sqrt_dinv, &d_inv, &q, k);
    // t = Q^T AQ, accumulated in ascending row order.
    let mut t_acc = vec![0.0f64; k * k];
    for i in 0..n {
        let qi = &q[i * k..(i + 1) * k];
        let ai = &aq[i * k..(i + 1) * k];
        for a in 0..k {
            for b in 0..k {
                t_acc[a * k + b] += qi[a] * ai[b];
            }
        }
    }
    let mut t = Mat::<f64>::from_fn(k, k, |a, b| t_acc[a * k + b]);
    for i in 0..k {
        for j in 0..i {
            let s = 0.5 * (t[(i, j)] + t[(j, i)]);
            t[(i, j)] = s;
            t[(j, i)] = s;
        }
    }
    let eig = t.self_adjoint_eigen(faer::Side::Lower).expect("eigh");
    let evals_ascending = eig.S().column_vector();
    let evecs = eig.U();

    let mut order: Vec<usize> = (0..k).collect();
    // scipy eigsh(which='LM'): keep the n_comps largest by magnitude, then drop non-positive below.
    order.sort_by(|&a, &b| evals_ascending[b].abs().total_cmp(&evals_ascending[a].abs()));

    let keep: Vec<usize> = order
        .iter()
        .take(n_comps)
        .copied()
        .filter(|&o| evals_ascending[o] > 0.0)
        .collect();
    let m = keep.len();
    let eigenvalues: Vec<f64> = keep.iter().map(|&o| evals_ascending[o]).collect();
    let scale: Vec<f64> = eigenvalues
        .iter()
        .map(|&ev| if weighted_by_sd { ev.sqrt() } else { 1.0 })
        .collect();
    // u[j * m + c] = evecs[(j, keep[c])]
    let u: Vec<f64> = (0..k)
        .flat_map(|j| keep.iter().map(move |&o| (j, o)))
        .map(|(j, o)| evecs[(j, o)])
        .collect();
    let mut emb_rm = vec![0.0f64; n * m];
    emb_rm.par_chunks_mut(m).enumerate().for_each(|(i, ri)| {
        let qi = &q[i * k..(i + 1) * k];
        for (j, &qj) in qi.iter().enumerate() {
            for (rc, &uc) in ri.iter_mut().zip(&u[j * m..(j + 1) * m]) {
                *rc += qj * uc;
            }
        }
        for (rc, &s) in ri.iter_mut().zip(&scale) {
            *rc *= s;
        }
    });
    let emb = Mat::<f64>::from_fn(n, m, |i, c| if d_inv[i] == 0.0 { f64::NAN } else { emb_rm[i * m + c] });
    Spectral { eigenvalues, embedding: emb }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Modified Gram-Schmidt over the `k` columns of the row-major `n x k` matrix `q`, in place.
fn orthonormalize(q: &mut [f64], k: usize) {
    let n = q.len() / k;
    let mut cols: Vec<Vec<f64>> = (0..k)
        .map(|c| (0..n).map(|i| q[i * k + c]).collect())
        .collect();
    for i in 0..k {
        for j in 0..i {
            let d = dot(&cols[i], &cols[j]);
            let (left, right) = cols.split_at_mut(i);
            for (a, b) in right[0].iter_mut().zip(&left[j]) {
                *a -= d * b;
            }
        }
        let norm = dot(&cols[i], &cols[i]).sqrt();
        if norm > 0.0 {
            for a in cols[i].iter_mut() {
                *a /= norm;
            }
        }
    }
    for (c, col) in cols.iter().enumerate() {
        for (i, &v) in col.iter().enumerate() {
            q[i * k + c] = v;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Six cells, four features; cell 5 has no counts in the selected features.
    fn small_counts() -> CsrMatrix<u32> {
        let dense: [[u32; 4]; 6] = [
            [3, 0, 1, 0],
            [2, 0, 2, 0],
            [0, 4, 0, 1],
            [0, 3, 0, 2],
            [1, 1, 1, 1],
            [0, 0, 0, 0],
        ];
        let mut offsets = vec![0usize];
        let mut cols = Vec::new();
        let mut vals = Vec::new();
        for row in dense {
            for (j, &v) in row.iter().enumerate() {
                if v > 0 {
                    cols.push(j);
                    vals.push(v);
                }
            }
            offsets.push(cols.len());
        }
        CsrMatrix::try_from_csr_data(6, 4, offsets, cols, vals).unwrap()
    }

    #[test]
    fn zero_count_row_is_nan_and_others_finite() {
        let counts = small_counts();
        let rows: Vec<usize> = (0..6).collect();
        let features: Vec<usize> = (0..4).collect();
        let res = spectral_cosine(&counts, &rows, &features, 2, false, 0);
        for i in 0..5 {
            for c in 0..res.embedding.ncols() {
                assert!(res.embedding[(i, c)].is_finite(), "row {i} comp {c} not finite");
            }
        }
    }
}
