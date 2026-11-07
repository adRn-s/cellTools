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

    let mut x_rows: Vec<Vec<(usize, f64)>> = Vec::with_capacity(n);
    for &c in rows {
        let row = counts.row(c);
        let mut r: Vec<(usize, f64)> = row
            .col_indices()
            .iter()
            .zip(row.values())
            .filter(|(&t, _)| col_of[t] != usize::MAX)
            .map(|(&t, &v)| (col_of[t], v as f64))
            .collect();
        r.sort_by_key(|x| x.0);
        x_rows.push(r);
    }

    let mut nnz_cells = vec![0usize; f];
    for r in &x_rows {
        for &(j, _) in r {
            nnz_cells[j] += 1;
        }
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

    x_rows.par_iter_mut().for_each(|r| {
        let mut norm2 = 0.0;
        for e in r.iter_mut() {
            e.1 *= w[e.0];
            norm2 += e.1 * e.1;
        }
        let norm = norm2.sqrt();
        if norm > 0.0 {
            for e in r.iter_mut() {
                e.1 /= norm;
            }
        }
    });

    let col_sum = x_rows.par_iter().fold(
        || vec![0.0; f],
        |mut acc, r| {
            for &(j, v) in r {
                acc[j] += v;
            }
            acc
        },
    ).reduce(
        || vec![0.0; f],
        |mut a, b| {
            for (ai, bi) in a.iter_mut().zip(&b) {
                *ai += bi;
            }
            a
        },
    );

    let d_inv: Vec<f64> = x_rows
        .par_iter()
        .map(|r| {
            let d: f64 = r.iter().map(|&(j, v)| v * col_sum[j]).sum();
            1.0 / (d - 1.0)
        })
        .collect();
    let sqrt_dinv: Vec<f64> = d_inv.iter().map(|&v| v.sqrt()).collect();

    let apply_y = |v: &[f64]| -> Vec<f64> {
        x_rows
            .par_iter()
            .enumerate()
            .map(|(i, r)| {
                sqrt_dinv[i] * r.iter().map(|&(j, x)| x * v[j]).sum::<f64>()
            })
            .collect()
    };

    let apply_yt = |u: &[f64]| -> Vec<f64> {
        let chunk_size = (n / rayon::current_num_threads()).max(1);
        x_rows
            .par_chunks(chunk_size)
            .enumerate()
            .map(|(chunk_idx, chunk)| {
                let mut local_out = vec![0.0; f];
                let start_i = chunk_idx * chunk_size;
                for (local_i, r) in chunk.iter().enumerate() {
                    let i = start_i + local_i;
                    let s = sqrt_dinv[i] * u[i];
                    for &(j, x) in r {
                        local_out[j] += x * s;
                    }
                }
                local_out
            })
            .reduce(
                || vec![0.0; f],
                |mut a, b| {
                    for (ai, bi) in a.iter_mut().zip(&b) {
                        *ai += bi;
                    }
                    a
                },
            )
    };

    let op = |v: &[f64]| -> Vec<f64> {
        let ytv = apply_yt(v);
        let yyt = apply_y(&ytv);
        (0..n).into_par_iter().map(|i| yyt[i] - d_inv[i] * v[i]).collect()
    };

    let k = n_comps + 20;
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut q: Vec<Vec<f64>> = (0..k)
        .map(|_| (0..n).map(|_| rng.random::<f64>() - 0.5).collect())
        .collect();
    orthonormalize(&mut q);
    for _ in 0..30 {
        q = q.iter().map(|col| op(col)).collect();
        orthonormalize(&mut q);
    }

    let aq: Vec<Vec<f64>> = q.iter().map(|col| op(col)).collect();
    let mut t = Mat::<f64>::zeros(k, k);
    for i in 0..k {
        for j in 0..k {
            t[(i, j)] = dot(&q[i], &aq[j]);
        }
    }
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

    let mut eigenvalues = Vec::new();
    let mut cols: Vec<Vec<f64>> = Vec::new();
    for &o in order.iter().take(n_comps) {
        let ev = evals_ascending[o];
        let mut vec_n = vec![0f64; n];
        for j in 0..k {
            let s = evecs[(j, o)];
            for i in 0..n {
                vec_n[i] += q[j][i] * s;
            }
        }
        eigenvalues.push(ev);
        cols.push(vec_n);
    }

    let keep: Vec<usize> = (0..eigenvalues.len())
        .filter(|&c| eigenvalues[c] > 0.0)
        .collect();
    let mut emb = Mat::<f64>::zeros(n, keep.len());
    for (out_c, &c) in keep.iter().enumerate() {
        let scale = if weighted_by_sd { eigenvalues[c].sqrt() } else { 1.0 };
        for i in 0..n {
            emb[(i, out_c)] = cols[c][i] * scale;
        }
    }
    let kept_evals: Vec<f64> = keep.iter().map(|&c| eigenvalues[c]).collect();
    Spectral {
        eigenvalues: kept_evals,
        embedding: emb,
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn orthonormalize(q: &mut [Vec<f64>]) {
    for i in 0..q.len() {
        for j in 0..i {
            let d = dot(&q[i], &q[j]);
            let (left, right) = q.split_at_mut(i);
            for (a, b) in right[0].iter_mut().zip(&left[j]) {
                *a -= d * b;
            }
        }
        let norm = dot(&q[i], &q[i]).sqrt();
        if norm > 0.0 {
            for a in q[i].iter_mut() {
                *a /= norm;
            }
        }
    }
}
