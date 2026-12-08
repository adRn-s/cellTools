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

/// `--n-features auto`: the number of features detected in at least `min_frac` of the passing cells (and in at least
/// two cells), clamped to `[10_000, 1_000_000]`. A feature seen in fewer cells than the smallest group worth
/// resolving cannot separate cells, and the count scales with the feature space (500 bp tiles vs peaks) and the
/// number of cells, which a fixed number does not.
pub fn auto_n_features(counts: &CsrMatrix<u32>, pass: &[bool], min_frac: f64) -> usize {
    detected_features(counts, pass, min_frac).clamp(10_000, 1_000_000)
}

/// Number of features detected in at least `min_frac` of the passing cells and in at least two cells.
pub fn detected_features(counts: &CsrMatrix<u32>, pass: &[bool], min_frac: f64) -> usize {
    let n_pass = pass.iter().filter(|&&p| p).count();
    let mut det = vec![0u32; counts.ncols()];
    for (c, row) in counts.row_iter().enumerate() {
        if pass[c] {
            for (&t, &v) in row.col_indices().iter().zip(row.values()) {
                if v > 0 {
                    det[t] += 1;
                }
            }
        }
    }
    let need = ((min_frac * n_pass as f64).ceil() as u32).max(2);
    det.iter().filter(|&&d| d >= need).count()
}

/// `--n-features`: a fixed number, or `auto[:F][,max=N]` (F in (0, 1), default 0.005; N an optional ceiling).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NFeatures {
    Fixed(usize),
    Auto { frac: f64, max: Option<usize> },
}

pub fn parse_n_features(s: &str) -> Result<NFeatures, String> {
    let bad = || format!("--n-features '{s}': a positive number, 'auto', 'auto:F' (F in (0, 1)), optionally with ',max=N' (N >= 1), e.g. auto,max=100000");
    let (head, tail) = match s.split_once(',') {
        Some((h, t)) => (h, Some(t)),
        None => (s, None),
    };
    let frac = if head == "auto" {
        0.005
    } else if let Some(f) = head.strip_prefix("auto:") {
        f.parse::<f64>().ok().filter(|f| *f > 0.0 && *f < 1.0).ok_or_else(bad)?
    } else if tail.is_none() {
        return head.parse::<usize>().ok().filter(|&n| n >= 1).map(NFeatures::Fixed).ok_or_else(bad);
    } else {
        return Err(bad());
    };
    let max = match tail {
        None => None,
        Some(t) => Some(t.strip_prefix("max=").and_then(|n| n.parse::<usize>().ok()).filter(|&n| n >= 1).ok_or_else(bad)?),
    };
    Ok(NFeatures::Auto { frac, max })
}

/// What `resolve_n_features_choice` decided: the number of features, how many the detection rule gave before the
/// ceiling (`None` for a fixed number), and whether the ceiling lowered it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NFeaturesChoice {
    pub n: usize,
    pub detected: Option<usize>,
    pub capped: bool,
}

pub fn resolve_n_features_choice(spec: NFeatures, counts: &CsrMatrix<u32>, pass: &[bool]) -> NFeaturesChoice {
    match spec {
        NFeatures::Fixed(n) => NFeaturesChoice { n, detected: None, capped: false },
        NFeatures::Auto { frac, max } => {
            let d = auto_n_features(counts, pass, frac);
            let n = max.map_or(d, |m| d.min(m));
            NFeaturesChoice { n, detected: Some(d), capped: n < d }
        }
    }
}

/// Resolves the spec to a number of features; `auto` is the detection rule of `auto_n_features`, lowered to `max` if given.
pub fn resolve_n_features(spec: NFeatures, counts: &CsrMatrix<u32>, pass: &[bool]) -> usize {
    resolve_n_features_choice(spec, counts, pass).n
}

/// The stderr line that names the chosen value and the rule applied (none for a fixed number). `cells` is the
/// description of the cells the fraction refers to ("cells passing QC", "scored cells").
pub fn n_features_message(tool: &str, arg: &str, spec: NFeatures, choice: &NFeaturesChoice, cells: &str) -> Option<String> {
    let NFeatures::Auto { frac, max } = spec else { return None };
    let mut m = format!("{tool}: --n-features {arg}: {} features detected in >= {:.2}% of the {cells}", choice.detected.unwrap_or(choice.n), 100.0 * frac);
    if let Some(mx) = max {
        if choice.capped {
            m = format!("{tool}: --n-features {arg}: {} features, the ceiling max={mx} applied (>= {:.2}% rule gave {}) over the {cells}", choice.n, 100.0 * frac, choice.detected.unwrap_or(0));
        } else {
            m.push_str(&format!("; ceiling max={mx} not reached"));
        }
    }
    Some(m)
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
        let nnz = self.indices.len();
        let n_rows = self.indptr.len() - 1;
        // Contiguous source-row chunks. Counting per (chunk, column) and prefix-summing over chunks gives each chunk
        // a disjoint slice of every output column, so filling chunk by chunk keeps source rows ascending per column.
        let n_chunks = rayon::current_num_threads().max(1).min(n_rows.max(1));
        let rows_per = n_rows.div_ceil(n_chunks).max(1);
        let chunk_ranges: Vec<std::ops::Range<usize>> = (0..n_chunks)
            .map(|c| (c * rows_per).min(n_rows)..((c + 1) * rows_per).min(n_rows))
            .collect();
        let counts: Vec<Vec<usize>> = chunk_ranges
            .par_iter()
            .map(|rr| {
                let mut cnt = vec![0usize; n_cols];
                for p in self.indptr[rr.start]..self.indptr[rr.end] {
                    cnt[self.indices[p] as usize] += 1;
                }
                cnt
            })
            .collect();
        let mut indices = vec![0u32; nnz];
        let mut data = vec![0.0f64; nnz];
        // Per chunk, one (index, data) slice per output column, in column order.
        let mut per_chunk: Vec<Vec<(&mut [u32], &mut [f64])>> =
            (0..n_chunks).map(|_| Vec::with_capacity(n_cols)).collect();
        let mut idx_rest: &mut [u32] = &mut indices;
        let mut dat_rest: &mut [f64] = &mut data;
        for j in 0..n_cols {
            for c in 0..n_chunks {
                let len = counts[c][j];
                let (ih, it) = idx_rest.split_at_mut(len);
                let (dh, dt) = dat_rest.split_at_mut(len);
                per_chunk[c].push((ih, dh));
                idx_rest = it;
                dat_rest = dt;
            }
        }
        per_chunk.into_par_iter().zip(chunk_ranges.into_par_iter()).for_each(|(mut slots, rr)| {
            let mut cur = vec![0usize; n_cols];
            for i in rr {
                for p in self.indptr[i]..self.indptr[i + 1] {
                    let j = self.indices[p] as usize;
                    slots[j].0[cur[j]] = i as u32;
                    slots[j].1[cur[j]] = self.data[p];
                    cur[j] += 1;
                }
            }
        });
        Csr { indptr, indices, data }
    }
}

/// Columns of `q` handled per pass. The accumulator for one strip lives in registers while a whole CSR row is scanned.
const STRIP: usize = 24;

/// `sum_p val[p] * src[idx[p]]` over `STRIP`-wide rows of `src`, accumulated in ascending `p` from 0.0,
/// the same order and operations (separate multiply and add, no FMA) as a plain scalar loop.
#[inline(always)]
fn gather_strip(idx: &[u32], val: &[f64], src: &[f64]) -> [f64; STRIP] {
    let mut acc = [0.0f64; STRIP];
    for (&j, &x) in idx.iter().zip(val) {
        let r: &[f64; STRIP] = src[j as usize * STRIP..][..STRIP].try_into().unwrap();
        for c in 0..STRIP {
            acc[c] += x * r[c];
        }
    }
    acc
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn gather_strip_avx2(idx: &[u32], val: &[f64], src: &[f64]) -> [f64; STRIP] {
    gather_strip(idx, val, src)
}

/// AVX2 is used when present. FMA is deliberately not enabled: fused rounding would change the result.
fn gather(avx2: bool, idx: &[u32], val: &[f64], src: &[f64]) -> [f64; STRIP] {
    #[cfg(target_arch = "x86_64")]
    if avx2 {
        // SAFETY: `avx2` is only true when `is_x86_feature_detected!("avx2")` returned true.
        return unsafe { gather_strip_avx2(idx, val, src) };
    }
    let _ = avx2;
    gather_strip(idx, val, src)
}

fn has_avx2() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        is_x86_feature_detected!("avx2")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

/// `out = Y Y^T q - D^-1 q` for row-major `n x k` blocks `q`, where `Y = diag(sqrt_dinv) X`.
/// `x` is X in CSR (rows = cells), `xt` is X^T in CSR (rows = features). Each output element is produced
/// by exactly one thread in a fixed summation order, so the result does not depend on the thread count.
/// The `k` columns are processed in strips of `STRIP`; intermediates are stored strip-major so that one pass
/// gathers from one contiguous slab. The arithmetic per element is identical to the straightforward loops.
fn apply_block(x: &Csr, xt: &Csr, sqrt_dinv: &[f64], d_inv: &[f64], q: &[f64], k: usize) -> Vec<f64> {
    let n = x.indptr.len() - 1;
    let f = xt.indptr.len() - 1;
    const FEAT_BLOCK: usize = 64;
    const ROW_BLOCK: usize = 16;
    let nstrips = k.div_ceil(STRIP);
    let avx2 = has_avx2();

    // qs[s][i][c] = sqrt_dinv[i] * q[i][s*STRIP + c] (zero beyond k)
    let mut qs = vec![0.0f64; nstrips * n * STRIP];
    for (s, slab) in qs.chunks_exact_mut(n * STRIP).enumerate() {
        slab.par_chunks_mut(STRIP).enumerate().for_each(|(i, r)| {
            for (c, rc) in r.iter_mut().enumerate() {
                let col = s * STRIP + c;
                if col < k {
                    *rc = sqrt_dinv[i] * q[i * k + col];
                }
            }
        });
    }

    // z[s][j][c] = sum_i X[i][j] * qs[s][i][c], i ascending
    let mut z = vec![0.0f64; nstrips * f * STRIP];
    for (qs_s, z_s) in qs.chunks_exact(n * STRIP).zip(z.chunks_exact_mut(f * STRIP)) {
        z_s.par_chunks_mut(STRIP * FEAT_BLOCK).enumerate().for_each(|(b, zb)| {
            for (jj, zj) in zb.chunks_exact_mut(STRIP).enumerate() {
                let j = b * FEAT_BLOCK + jj;
                let r = xt.indptr[j]..xt.indptr[j + 1];
                zj.copy_from_slice(&gather(avx2, &xt.indices[r.clone()], &xt.data[r], qs_s));
            }
        });
    }
    drop(qs);

    // out = S X z - D^-1 q, n x k
    let mut out = vec![0.0f64; n * k];
    for (s, z_s) in z.chunks_exact(f * STRIP).enumerate() {
        out.par_chunks_mut(k * ROW_BLOCK).enumerate().for_each(|(b, ob)| {
            for (ii, oi) in ob.chunks_exact_mut(k).enumerate() {
                let i = b * ROW_BLOCK + ii;
                let r = x.indptr[i]..x.indptr[i + 1];
                let acc = gather(avx2, &x.indices[r.clone()], &x.data[r], z_s);
                let (sd, d) = (sqrt_dinv[i], d_inv[i]);
                for (c, &a) in acc.iter().enumerate() {
                    let col = s * STRIP + c;
                    if col < k {
                        oi[col] = sd * a - d * q[i * k + col];
                    }
                }
            }
        });
    }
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
    // Each row is independent: build and sort it in parallel, then concatenate in row order.
    let row_entries: Vec<Vec<(u32, f64)>> = rows
        .par_iter()
        .map(|&c| {
            let row = counts.row(c);
            let mut tmp: Vec<(u32, f64)> = row
                .col_indices()
                .iter()
                .zip(row.values())
                .filter(|(&t, _)| col_of[t] != usize::MAX)
                .map(|(&t, &v)| (col_of[t] as u32, v as f64))
                .collect();
            tmp.sort_by_key(|x| x.0);
            tmp
        })
        .collect();
    let nnz: usize = row_entries.iter().map(Vec::len).sum();
    let mut indices: Vec<u32> = Vec::with_capacity(nnz);
    let mut data: Vec<f64> = Vec::with_capacity(nnz);
    for entries in &row_entries {
        for &(j, v) in entries {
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

    // One task per row; each row keeps ascending-position order, so results are bitwise identical to the serial loop.
    let indptr = &x.indptr;
    let indices = &x.indices;
    let w = &w;
    let mut rows_data: Vec<&mut [f64]> = Vec::with_capacity(n);
    let mut rest: &mut [f64] = &mut x.data;
    for r in 0..n {
        let (head, tail) = rest.split_at_mut(indptr[r + 1] - indptr[r]);
        rows_data.push(head);
        rest = tail;
    }
    rows_data.into_par_iter().enumerate().for_each(|(r, drow)| {
        let base = indptr[r];
        let mut norm2 = 0.0;
        for (q, v) in drow.iter_mut().enumerate() {
            *v *= w[indices[base + q] as usize];
            norm2 += *v * *v;
        }
        let norm = norm2.sqrt();
        if norm > 0.0 {
            for v in drow.iter_mut() {
                *v /= norm;
            }
        }
    });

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
    // EXPERIMENT (analysis/spectral-iters): CELLSPECTRAL_ITERS overrides the 30 iterations, CELLSPECTRAL_TRACE=1 prints the
    // per-iteration change of the block to stderr. Not a final interface.
    let iters: usize = std::env::var("CELLSPECTRAL_ITERS").ok().and_then(|v| v.parse().ok()).unwrap_or(30);
    let trace = std::env::var("CELLSPECTRAL_TRACE").is_ok();
    for it in 0..iters {
        let y = apply_block(&x, &xt, &sqrt_dinv, &d_inv, &q, k);
        let y_keep = trace.then(|| y.clone());
        let prev = std::mem::replace(&mut q, y);
        orthonormalize(&mut q, k);
        if let Some(y) = y_keep {
            trace_change(it + 1, &prev, &y, &q, k, n_comps);
        }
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
/// EXPERIMENT: for the first m columns (m = 10 and n_comps) of the block, print to stderr
/// `TRACE iter m ang res`: ang = 1 - mean principal-angle cosine between the previous and the new iterate,
/// res = relative residual ||Y_m - Q_m (Q_m^T Y_m)||_F / ||Y_m||_F of the previous iterate (Y = A Q before orthonormalising).
fn trace_change(iter: usize, prev: &[f64], y: &[f64], new: &[f64], k: usize, n_comps: usize) {
    let n = prev.len() / k;
    for m in [10usize, n_comps] {
        let mut s = vec![0.0f64; m * m];
        let mut g = vec![0.0f64; m * m];
        let mut ynorm2 = 0.0;
        for i in 0..n {
            let (p, nw, yi) = (&prev[i * k..i * k + m], &new[i * k..i * k + m], &y[i * k..i * k + m]);
            for a in 0..m {
                ynorm2 += yi[a] * yi[a];
                for b in 0..m {
                    s[a * m + b] += p[a] * nw[b];
                    g[a * m + b] += p[a] * yi[b];
                }
            }
        }
        let sm = Mat::<f64>::from_fn(m, m, |a, b| s[a * m + b]);
        let sv = sm.singular_values().expect("svd");
        let ang = 1.0 - sv.iter().sum::<f64>() / m as f64;
        let g2: f64 = g.iter().map(|v| v * v).sum();
        let res = ((ynorm2 - g2).max(0.0) / ynorm2).sqrt();
        eprintln!("TRACE {iter} {m} {ang:.6e} {res:.6e}");
    }
}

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
    #[test]
    fn detected_features_counts_by_cell_fraction() {
        // 100 cells (the last 20 do not pass), feature j is detected in the first j+1 of the passing 80 cells
        let mut tri = nalgebra_sparse::coo::CooMatrix::<u32>::new(100, 10);
        for j in 0..10usize {
            for c in 0..=(j * 8).min(79) {
                tri.push(c, j, 1);
            }
        }
        let m = CsrMatrix::from(&tri);
        let pass: Vec<bool> = (0..100).map(|c| c < 80).collect();
        // feature j is seen in 8j+1 cells: need >= 40 (50% of 80) -> j >= 5 -> 5 features
        assert_eq!(detected_features(&m, &pass, 0.5), 5);
        // a tiny fraction still needs two cells: feature 0 (one cell) is out
        assert_eq!(detected_features(&m, &pass, 0.0001), 9);
        // the clamp keeps tiny matrices at the floor
        assert_eq!(auto_n_features(&m, &pass, 0.5), 10_000);
    }

    #[test]
    fn n_features_spec_parses_numbers_and_auto() {
        assert_eq!(parse_n_features("50000"), Ok(NFeatures::Fixed(50_000)));
        assert_eq!(parse_n_features("auto"), Ok(NFeatures::Auto { frac: 0.005, max: None }));
        assert_eq!(parse_n_features("auto:0.02"), Ok(NFeatures::Auto { frac: 0.02, max: None }));
        assert_eq!(parse_n_features("auto,max=100000"), Ok(NFeatures::Auto { frac: 0.005, max: Some(100_000) }));
        assert_eq!(parse_n_features("auto:0.02,max=150000"), Ok(NFeatures::Auto { frac: 0.02, max: Some(150_000) }));
        for bad in ["0", "-3", "auto:0", "auto:1", "auto:x", "autox", "1.5", "", "auto,", "auto,max=", "auto,max=0", "auto,max=x", "auto,min=5", "auto,max=5,max=6", "50000,max=5", "max=5"] {
            assert!(parse_n_features(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn auto_ceiling_lowers_only_when_it_binds_and_is_reported() {
        let mut tri = nalgebra_sparse::coo::CooMatrix::new(100, 20_000);
        for c in 0..100 {
            for j in 0..20_000 {
                tri.push(c, j, 1u32);
            }
        }
        let m = CsrMatrix::from(&tri);
        let pass = vec![true; 100];
        let up = parse_n_features("auto").unwrap();
        let c0 = resolve_n_features_choice(up, &m, &pass);
        assert_eq!(c0, NFeaturesChoice { n: 20_000, detected: Some(20_000), capped: false });
        let capped = parse_n_features("auto,max=15000").unwrap();
        let c1 = resolve_n_features_choice(capped, &m, &pass);
        assert_eq!(c1, NFeaturesChoice { n: 15_000, detected: Some(20_000), capped: true });
        assert_eq!(resolve_n_features(capped, &m, &pass), 15_000);
        let loose = parse_n_features("auto,max=30000").unwrap();
        let c2 = resolve_n_features_choice(loose, &m, &pass);
        assert_eq!((c2.n, c2.capped), (20_000, false));
        // a ceiling below the 10000 floor still wins
        assert_eq!(resolve_n_features(parse_n_features("auto,max=500").unwrap(), &m, &pass), 500);
        // messages: none for a fixed number; the plain auto line is unchanged; a cap names the value and the rule
        let fixed = parse_n_features("300").unwrap();
        assert_eq!(n_features_message("t", "300", fixed, &resolve_n_features_choice(fixed, &m, &pass), "cells"), None);
        assert_eq!(n_features_message("t", "auto", up, &c0, "100 cells").unwrap(), "t: --n-features auto: 20000 features detected in >= 0.50% of the 100 cells");
        let m1 = n_features_message("t", "auto,max=15000", capped, &c1, "100 cells").unwrap();
        assert!(m1.contains("15000 features") && m1.contains("max=15000 applied") && m1.contains("gave 20000"), "{m1}");
        let m2 = n_features_message("t", "auto,max=30000", loose, &c2, "100 cells").unwrap();
        assert!(m2.contains("20000 features detected") && m2.contains("max=30000 not reached"), "{m2}");
    }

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

    /// Plain serial transpose used as the reference: row-major scan, ascending source row per output row.
    fn serial_transpose(x: &Csr, n_cols: usize) -> Csr {
        let mut indptr = vec![0usize; n_cols + 1];
        for &j in &x.indices {
            indptr[j as usize + 1] += 1;
        }
        for j in 0..n_cols {
            indptr[j + 1] += indptr[j];
        }
        let mut next = indptr.clone();
        let mut indices = vec![0u32; x.indices.len()];
        let mut data = vec![0.0f64; x.indices.len()];
        for i in 0..x.indptr.len() - 1 {
            for p in x.indptr[i]..x.indptr[i + 1] {
                let j = x.indices[p] as usize;
                indices[next[j]] = i as u32;
                data[next[j]] = x.data[p];
                next[j] += 1;
            }
        }
        Csr { indptr, indices, data }
    }

    /// Random sparse matrix (LCG-seeded, fixed) with nonzero counts; large enough to span several parallel chunks.
    fn random_csr(n_rows: usize, n_cols: usize, seed: u64) -> Csr {
        let mut state = seed;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u64
        };
        let mut indptr = vec![0usize];
        let mut indices = Vec::new();
        let mut data = Vec::new();
        for _ in 0..n_rows {
            for j in 0..n_cols {
                if next() % 5 == 0 {
                    indices.push(j as u32);
                    data.push((next() % 1000) as f64 / 7.0 + 0.5);
                }
            }
            indptr.push(indices.len());
        }
        Csr { indptr, indices, data }
    }

    #[test]
    fn parallel_transpose_matches_serial_reference() {
        let x = random_csr(997, 131, 42);
        let par = x.transpose(131);
        let ser = serial_transpose(&x, 131);
        assert_eq!(par.indptr, ser.indptr);
        assert_eq!(par.indices, ser.indices);
        assert_eq!(par.data.len(), ser.data.len());
        for (a, b) in par.data.iter().zip(&ser.data) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }

    /// The pre-strip implementation: plain per-element loops, ascending order, separate multiply and add.
    fn naive_apply_block(x: &Csr, xt: &Csr, sqrt_dinv: &[f64], d_inv: &[f64], q: &[f64], k: usize) -> Vec<f64> {
        let n = x.indptr.len() - 1;
        let f = xt.indptr.len() - 1;
        let mut z = vec![0.0f64; f * k];
        for j in 0..f {
            for p in xt.indptr[j]..xt.indptr[j + 1] {
                let i = xt.indices[p] as usize;
                for c in 0..k {
                    z[j * k + c] += xt.data[p] * (sqrt_dinv[i] * q[i * k + c]);
                }
            }
        }
        let mut out = vec![0.0f64; n * k];
        for i in 0..n {
            for p in x.indptr[i]..x.indptr[i + 1] {
                let j = x.indices[p] as usize;
                for c in 0..k {
                    out[i * k + c] += x.data[p] * z[j * k + c];
                }
            }
            for c in 0..k {
                out[i * k + c] = sqrt_dinv[i] * out[i * k + c] - d_inv[i] * q[i * k + c];
            }
        }
        out
    }

    #[test]
    fn apply_block_matches_naive_reference_bitwise() {
        let (n, f) = (131, 173);
        let x = random_csr(n, f, 7);
        let xt = serial_transpose(&x, f);
        let mut state = 99u64;
        let mut rnd = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((state >> 11) as f64 / (1u64 << 53) as f64) - 0.5
        };
        let sqrt_dinv: Vec<f64> = (0..n).map(|_| rnd().abs() + 0.1).collect();
        let d_inv: Vec<f64> = sqrt_dinv.iter().map(|s| s * s).collect();
        // k below, equal to, between and above multiples of STRIP.
        for k in [1, STRIP - 1, STRIP, STRIP + 1, 2 * STRIP + 5] {
            let q: Vec<f64> = (0..n * k).map(|_| rnd()).collect();
            let got = apply_block(&x, &xt, &sqrt_dinv, &d_inv, &q, k);
            let want = naive_apply_block(&x, &xt, &sqrt_dinv, &d_inv, &q, k);
            assert_eq!(got.len(), want.len());
            for (a, b) in got.iter().zip(&want) {
                assert_eq!(a.to_bits(), b.to_bits(), "k={k}");
            }
        }
    }
}
