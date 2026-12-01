//! scRNA-rs: RNA QC → normalize → seurat_v3 HVG → scale → PCA, written to an AnnData zarr.

use anndata::data::{DataFrameIndex, DynCsrMatrix};
use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{DataFrame, NamedFrom, Series};
use celltools_graph::h5::read_10x_h5;
use celltools_graph::metrics::{mad_lower_bound, mad_upper_bound};
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "scRNA", about = "RNA QC, normalization, HVG and PCA on a 10x h5")]
struct Args {
    #[arg(short, long, help = "10x filtered_feature_bc_matrix.h5")]
    input: PathBuf,
    #[arg(short, long, help = "output AnnData zarr")]
    output: PathBuf,
    /// RNA cell filter: n_genes >= this. "auto" derives it from the data
    /// (MAD lower bound on log1p n_genes, k=3).
    #[arg(long, default_value = "200")]
    min_genes: String,
    /// RNA cell filter: pct_mt < this. "auto" derives it from the data
    /// (MAD upper bound on pct_mt, k=3).
    #[arg(long, default_value = "20")]
    max_pct_mt: String,
    #[arg(long, default_value = "MT-")]
    mt_prefix: String,
    #[arg(long, default_value_t = 3)]
    min_cells: usize,
    #[arg(long, default_value_t = 1e4)]
    target_sum: f64,
    #[arg(long, default_value_t = 2000)]
    n_hvg: usize,
    #[arg(long, default_value_t = 50)]
    n_pcs: usize,
    #[arg(long, default_value_t = 10.0)]
    scale_max: f64,
    #[arg(long, default_value_t = 0)]
    seed: u64,
    #[arg(short = 'p', long, default_value_t = 4)]
    threads: usize,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scRNA: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    faer::set_global_parallelism(faer::Par::rayon(a.threads));
    let m = read_10x_h5(&a.input)?;

    // 1. Gene Expression only.
    let keep_gex: Vec<bool> = m.feature_types.iter().map(|t| t == "Gene Expression").collect();
    let counts = filter_genes_by_mask(&m.counts, &keep_gex);
    let gene_ids: Vec<String> = m.gene_ids.iter().zip(&keep_gex).filter(|(_, k)| **k).map(|(g, _)| g.clone()).collect();
    let gene_names: Vec<String> = m.gene_names.iter().zip(&keep_gex).filter(|(_, k)| **k).map(|(g, _)| g.clone()).collect();
    let is_mt: Vec<bool> = gene_names.iter().map(|g| g.starts_with(&a.mt_prefix)).collect();
    if !is_mt.iter().any(|&m| m) {
        eprintln!("scRNA: warning: --mt-prefix '{}' matches no genes (match is case-sensitive; mouse uses 'mt-')", a.mt_prefix);
    }
    let n_cells_in = counts.nrows();

    // 2. Per-cell metrics, then cell filters, then gene filter (scanpy order).
    let mut total = vec![0f64; n_cells_in];
    let mut n_genes = vec![0usize; n_cells_in];
    let mut mt_sum = vec![0f64; n_cells_in];
    for (c, row) in counts.row_iter().enumerate() {
        for (&g, &v) in row.col_indices().iter().zip(row.values()) {
            total[c] += v as f64;
            n_genes[c] += 1;
            if is_mt[g] {
                mt_sum[c] += v as f64;
            }
        }
    }
    let pct_mt: Vec<f64> = (0..n_cells_in)
        .map(|c| if total[c] > 0.0 { 100.0 * mt_sum[c] / total[c] } else { 0.0 })
        .collect();

    let log_ng: Vec<f64> = n_genes.iter().map(|&g| (g as f64).ln_1p()).collect();
    // Gate on log1p n_genes: "auto" is the MAD lower bound (no round-trip, no clamp needed).
    let log_min_genes = if a.min_genes == "auto" {
        let t = mad_lower_bound(&log_ng, 3.0);
        eprintln!("scRNA: auto min_genes = {:.1} (MAD lower bound on log1p n_genes)", t.exp_m1().max(0.0));
        t
    } else {
        a.min_genes.parse::<f64>().with_context(|| format!("invalid --min-genes '{}' (number or 'auto')", a.min_genes))?.max(0.0).ln_1p()
    };
    let max_pct_mt = if a.max_pct_mt == "auto" {
        let t = mad_upper_bound(&pct_mt, 3.0);
        eprintln!("scRNA: auto max_pct_mt = {t:.2} (MAD upper bound on pct_mt)");
        t
    } else {
        a.max_pct_mt.parse::<f64>().with_context(|| format!("invalid --max-pct-mt '{}' (number or 'auto')", a.max_pct_mt))?
    };
    let pass_cell: Vec<bool> = (0..n_cells_in)
        .map(|c| log_ng[c] >= log_min_genes && pct_mt[c] < max_pct_mt)
        .collect();

    // Per-barcode QC table covers every input barcode.
    write_qc_tsv(&a.output, &m.barcodes, &total, &n_genes, &pct_mt, &pass_cell)?;

    let kept_cells: Vec<usize> = (0..n_cells_in).filter(|&c| pass_cell[c]).collect();
    if kept_cells.is_empty() {
        eprintln!("scRNA: no cells pass QC (min_genes={:.1}, max_pct_mt={max_pct_mt})", log_min_genes.exp_m1());
        std::process::exit(2);
    }

    // Gene filter: cells expressing the gene among passing cells.
    let mut gene_ncells = vec![0usize; gene_ids.len()];
    for &c in &kept_cells {
        for &g in counts.row(c).col_indices() {
            gene_ncells[g] += 1;
        }
    }
    let keep_gene: Vec<bool> = gene_ncells.iter().map(|&n| n >= a.min_cells).collect();
    let kept_genes: Vec<usize> = (0..gene_ids.len()).filter(|&g| keep_gene[g]).collect();
    let mut gene_new = vec![usize::MAX; gene_ids.len()];
    for (new, &old) in kept_genes.iter().enumerate() {
        gene_new[old] = new;
    }

    // Dense-ish working set: raw counts restricted to kept cells × kept genes.
    let (n, g) = (kept_cells.len(), kept_genes.len());
    let mut raw_rows: Vec<Vec<(usize, f32)>> = Vec::with_capacity(n);
    for &c in &kept_cells {
        let row = counts.row(c);
        let mut r: Vec<(usize, f32)> = row
            .col_indices()
            .iter()
            .zip(row.values())
            .filter(|(&gi, _)| keep_gene[gi])
            .map(|(&gi, &v)| (gene_new[gi], v as f32))
            .collect();
        r.sort_by_key(|x| x.0);
        raw_rows.push(r);
    }
    let cell_total: Vec<f64> = kept_cells.iter().map(|&c| total[c]).collect();

    // 3. Normalize: log1p(counts / total * target_sum).
    let norm_rows: Vec<Vec<(usize, f32)>> = raw_rows
        .iter()
        .zip(&cell_total)
        .map(|(r, &t)| {
            r.iter()
                .map(|&(j, v)| (j, ((v as f64 / t * a.target_sum).ln_1p()) as f32))
                .collect()
        })
        .collect();

    // 4. seurat_v3 HVG on counts.
    let stats = gene_stats(&raw_rows, g);
    let norm_var = seurat_v3_norm_var(&raw_rows, &stats, n);
    let hvg_rank = rank_top(&norm_var, a.n_hvg);
    let hvg_idx: Vec<usize> = (0..g).filter(|&j| hvg_rank[j].is_some()).collect();
    let n_hvg = hvg_idx.len();
    if n_hvg < 2 || a.n_pcs >= n.min(n_hvg) {
        bail!("n_pcs ({}) must be < min(n_cells, n_hvg) = {}", a.n_pcs, n.min(n_hvg));
    }

    // 5. Scale HVG columns: zero mean, unit variance (ddof=1), clip at scale_max.
    let mut hv_col = vec![0usize; g];
    for (new, &old) in hvg_idx.iter().enumerate() {
        hv_col[old] = new;
    }
    let mut dense = Mat::<f32>::zeros(n, n_hvg);
    for (i, r) in norm_rows.iter().enumerate() {
        for &(j, v) in r {
            if hv_col[j] != usize::MAX && hvg_rank[j].is_some() {
                dense[(i, hv_col[j])] = v;
            }
        }
    }
    scale_columns(&mut dense, a.scale_max as f32);

    // 6. PCA via thin SVD, svd_flip sign convention (largest-|value| entry positive per component).
    let (scores, var_ratio) = pca(&dense, a.n_pcs);

    // 7. Write AnnData zarr.
    let gene_names_kept: Vec<String> = kept_genes.iter().map(|&j| gene_names[j].clone()).collect();
    let gene_ids_kept: Vec<String> = kept_genes.iter().map(|&j| gene_ids[j].clone()).collect();
    let mut csr_offsets = vec![0usize; n + 1];
    let mut cols = Vec::new();
    let mut vals = Vec::new();
    let mut raw_vals = Vec::new();
    let mut raw_cols = Vec::new();
    let mut raw_offsets = vec![0usize; n + 1];
    for (i, (nr, rr)) in norm_rows.iter().zip(&raw_rows).enumerate() {
        for &(j, v) in nr {
            cols.push(j);
            vals.push(v);
        }
        csr_offsets[i + 1] = cols.len();
        for &(j, v) in rr {
            raw_cols.push(j);
            raw_vals.push(v as u32);
        }
        raw_offsets[i + 1] = raw_cols.len();
    }
    let x = CsrMatrix::try_from_csr_data(n, g, csr_offsets, cols, vals).map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let raw = CsrMatrix::try_from_csr_data(n, g, raw_offsets, raw_cols, raw_vals).map_err(|e| anyhow::anyhow!("{e:?}"))?;

    celltools_graph::store::prepare_output(&a.output)?;
    let ad: AnnData<Zarr> = AnnData::new(&a.output).context("create zarr")?;
    ad.set_x(ArrayData::from(DynCsrMatrix::from(x)))?;
    ad.layers().add("counts", ArrayData::from(DynCsrMatrix::from(raw)))?;
    ad.set_obs_names(DataFrameIndex::from(kept_barcodes(&m.barcodes, &kept_cells)))?;
    ad.set_var_names(DataFrameIndex::from(gene_names_kept.clone()))?;
    ad.set_obs(DataFrame::new(
        n,
        vec![
            Series::new("total_counts".into(), cell_total.clone()).into(),
            Series::new("n_genes_by_counts".into(), kept_cells.iter().map(|&c| n_genes[c] as u64).collect::<Vec<_>>()).into(),
            Series::new("pct_counts_mt".into(), kept_cells.iter().map(|&c| pct_mt[c]).collect::<Vec<_>>()).into(),
        ],
    )?)?;
    ad.set_var(DataFrame::new(
        g,
        vec![
            Series::new("gene_ids".into(), gene_ids_kept.clone()).into(),
            Series::new("highly_variable".into(), hvg_rank.iter().map(|r| r.is_some()).collect::<Vec<_>>()).into(),
            Series::new("means".into(), stats.iter().map(|s| s.0).collect::<Vec<f64>>()).into(),
            Series::new("variances".into(), stats.iter().map(|s| s.1).collect::<Vec<f64>>()).into(),
            Series::new("variances_norm".into(), norm_var.clone()).into(),
            Series::new("highly_variable_rank".into(), hvg_rank.iter().map(|r| r.map(|x| x as f64).unwrap_or(f64::NAN)).collect::<Vec<f64>>()).into(),
        ],
    )?)?;
    ad.obsm().add("X_pca", ArrayData::from(scores))?;
    ad.uns().add("pca_variance_ratio", ArrayData::from(ndarray::Array1::from(var_ratio)))?;
    Ok(())
}

fn kept_barcodes(all: &[String], kept: &[usize]) -> Vec<String> {
    kept.iter().map(|&c| all[c].clone()).collect()
}

fn write_qc_tsv(out: &PathBuf, barcodes: &[String], total: &[f64], n_genes: &[usize], pct_mt: &[f64], pass: &[bool]) -> Result<()> {
    let path = out.with_extension("qc.tsv");
    let mut f = std::io::BufWriter::new(std::fs::File::create(&path).with_context(|| path.display().to_string())?);
    writeln!(f, "barcode\ttotal_counts\tn_genes_by_counts\tpct_counts_mt\tpass_qc")?;
    for i in 0..barcodes.len() {
        writeln!(f, "{}\t{}\t{}\t{}\t{}", barcodes[i], total[i], n_genes[i], pct_mt[i], pass[i])?;
    }
    Ok(())
}

fn filter_genes_by_mask(m: &CsrMatrix<u32>, keep: &[bool]) -> CsrMatrix<u32> {
    let new_idx: Vec<usize> = {
        let mut acc = 0usize;
        keep.iter().map(|&k| { let v = acc; if k { acc += 1; } v }).collect()
    };
    let n_keep = keep.iter().filter(|&&k| k).count();
    let mut offsets = vec![0usize; m.nrows() + 1];
    let mut cols = Vec::new();
    let mut vals = Vec::new();
    for (r, row) in m.row_iter().enumerate() {
        for (&g, &v) in row.col_indices().iter().zip(row.values()) {
            if keep[g] {
                cols.push(new_idx[g]);
                vals.push(v);
            }
        }
        offsets[r + 1] = cols.len();
    }
    CsrMatrix::try_from_csr_data(m.nrows(), n_keep, offsets, cols, vals).expect("valid CSR")
}

/// Per-gene (mean, variance with ddof=1) over all kept cells, zeros included.
fn gene_stats(rows: &[Vec<(usize, f32)>], g: usize) -> Vec<(f64, f64)> {
    let n = rows.len() as f64;
    let mut s1 = vec![0f64; g];
    let mut s2 = vec![0f64; g];
    for r in rows {
        for &(j, v) in r {
            s1[j] += v as f64;
            s2[j] += (v as f64) * (v as f64);
        }
    }
    (0..g)
        .map(|j| {
            let mean = s1[j] / n;
            let var = if n > 1.0 { (s2[j] - n * mean * mean) / (n - 1.0) } else { 0.0 };
            (mean, var.max(0.0))
        })
        .collect()
}

/// seurat_v3 normalized variance per gene (scanpy `_highly_variable_genes_single_batch`).
fn seurat_v3_norm_var(rows: &[Vec<(usize, f32)>], stats: &[(f64, f64)], n: usize) -> Vec<f64> {
    let g = stats.len();
    // Loess of log10(var) on log10(mean) over genes with var > 0.
    let pts: Vec<(f64, f64)> = (0..g)
        .filter(|&j| stats[j].1 > 0.0 && stats[j].0 > 0.0)
        .map(|j| (stats[j].0.log10(), stats[j].1.log10()))
        .collect();
    let kd = loess_interpolate(&pts, 0.3);
    let nf = n as f64;
    let mut reg_std = vec![0f64; g];
    for j in 0..g {
        let (mean, _) = stats[j];
        let lm = if mean > 0.0 { mean.log10() } else { f64::NEG_INFINITY };
        let est = if mean > 0.0 { fit_at(&kd, lm) } else { f64::NAN };
        reg_std[j] = if est.is_finite() { 10f64.powf(est / 2.0) } else { 0.0 };
    }
    // Per-gene clip and sums of clipped counts.
    let mut sum_clip = vec![0f64; g];
    let mut sum_clip_sq = vec![0f64; g];
    for r in rows {
        for &(j, v) in r {
            let (mean, _) = stats[j];
            let clip = reg_std[j] * nf.sqrt() + mean;
            let c = (v as f64).min(clip);
            sum_clip[j] += c;
            sum_clip_sq[j] += c * c;
        }
    }
    (0..g)
        .map(|j| {
            let (mean, _) = stats[j];
            // Zero-count cells contribute 0 to sum_clip, so only nonzeros are accumulated above.
            if reg_std[j] == 0.0 {
                return f64::NAN;
            }
            let num = nf * mean * mean + sum_clip_sq[j] - 2.0 * mean * sum_clip[j];
            (num / (nf - 1.0)) / (reg_std[j] * reg_std[j])
        })
        .collect()
}

/// Rank by value descending; top `n` get Some(rank), NaN never ranks.
fn rank_top(values: &[f64], n: usize) -> Vec<Option<usize>> {
    let mut order: Vec<usize> = (0..values.len()).filter(|&j| values[j].is_finite()).collect();
    order.sort_by(|&a, &b| values[b].total_cmp(&values[a]).then(a.cmp(&b)));
    let mut out = vec![None; values.len()];
    for (rank, &j) in order.iter().take(n).enumerate() {
        out[j] = Some(rank);
    }
    out
}

/// skmisc/loess `surface='interpolate'` for one predictor (Cleveland kd-tree + cubic Hermite blend).
///
/// Bounding box = data range expanded by 0.005·range per side (loessf.f ehg126).
/// Cells split at the median point until a cell holds ≤ fc = floor(n·span·0.2) points
/// (loessc.c nf/cell). Each cell vertex gets the local quadratic fit value and slope;
/// evaluation is the cubic Hermite blend between the two bracketing vertices (ehg128).
struct Kd {
    /// sorted vertex positions
    v: Vec<f64>,
    /// fitted value at each vertex
    val: Vec<f64>,
    /// slope at each vertex
    slope: Vec<f64>,
}

fn loess_interpolate(pts: &[(f64, f64)], span: f64) -> Kd {
    let n = pts.len();
    let mut xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
    xs.sort_by(|a, b| a.total_cmp(b));
    let (lo, hi) = (xs[0], xs[n - 1]);
    let margin = 0.005 * (hi - lo).max(1e-12);
    let fc = ((n as f64) * span * 0.2).floor().max(1.0) as usize;

    // Build split points recursively over the sorted data.
    let mut cuts: Vec<f64> = vec![lo - margin, hi + margin];
    fn split(xs: &[f64], fc: usize, cuts: &mut Vec<f64>) {
        if xs.len() <= fc || xs.len() < 2 {
            return;
        }
        let m = xs.len() / 2;
        let mut sp = (xs[m - 1] + xs[m]) / 2.0;
        if xs[m - 1] == xs[m] {
            sp = xs[m];
        }
        cuts.push(sp);
        split(&xs[..m], fc, cuts);
        split(&xs[m..], fc, cuts);
    }
    split(&xs, fc, &mut cuts);
    cuts.sort_by(|a, b| a.total_cmp(b));
    cuts.dedup();

    // Vertex value and slope = local quadratic fit at each vertex.
    let val: Vec<f64> = cuts.iter().map(|&x0| local_quadratic_value(pts, x0, span)).collect();
    let slope: Vec<f64> = cuts.iter().map(|&x0| local_quadratic_slope(pts, x0, span)).collect();
    Kd { v: cuts, val, slope }
}

fn fit_at(kd: &Kd, x: f64) -> f64 {
    let n = kd.v.len();
    let x = x.clamp(kd.v[0], kd.v[n - 1]);
    let i = kd.v.partition_point(|&v| v <= x).clamp(1, n - 1);
    let (x0, x1) = (kd.v[i - 1], kd.v[i]);
    let h = (x - x0) / (x1 - x0);
    let d = x1 - x0;
    let phi0 = (1.0 - h).powi(2) * (1.0 + 2.0 * h);
    let phi1 = h * h * (3.0 - 2.0 * h);
    let psi0 = h * (1.0 - h).powi(2);
    let psi1 = h * h * (h - 1.0);
    phi0 * kd.val[i - 1] + phi1 * kd.val[i] + (psi0 * kd.slope[i - 1] + psi1 * kd.slope[i]) * d
}

/// Weighted local quadratic at x0 (tricube, q = floor(n·span) nearest points).
/// Returns (value, slope) at x0.
fn local_quadratic_fit(pts: &[(f64, f64)], x0: f64, span: f64) -> (f64, f64) {
    let n = pts.len();
    let q = ((span * n as f64).floor() as usize).clamp(3, n);
    let mut dist: Vec<f64> = pts.iter().map(|p| (p.0 - x0).abs()).collect();
    let mut sorted = dist.clone();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let h = sorted[q - 1].max(1e-12);
    let mut s = [[0f64; 3]; 3];
    let mut t = [0f64; 3];
    for (p, di) in pts.iter().zip(dist.iter_mut()) {
        let u = (*di / h).min(1.0);
        let w = (1.0 - u * u * u).powi(3);
        let dx = p.0 - x0;
        let basis = [1.0, dx, dx * dx];
        for r in 0..3 {
            t[r] += w * basis[r] * p.1;
            for c in 0..3 {
                s[r][c] += w * basis[r] * basis[c];
            }
        }
    }
    let b = solve3(s, t);
    (b[0], b[1])
}

fn local_quadratic_value(pts: &[(f64, f64)], x0: f64, span: f64) -> f64 {
    local_quadratic_fit(pts, x0, span).0
}

fn local_quadratic_slope(pts: &[(f64, f64)], x0: f64, span: f64) -> f64 {
    local_quadratic_fit(pts, x0, span).1
}

fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    // Gaussian elimination with partial pivoting; singular → zeros (falls back to 0 intercept).
    let mut m = [[0f64; 4]; 3];
    for r in 0..3 {
        m[r][..3].copy_from_slice(&a[r]);
        m[r][3] = b[r];
    }
    for col in 0..3 {
        let piv = (col..3).max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs())).unwrap();
        m.swap(col, piv);
        if m[col][col].abs() < 1e-300 {
            return [0.0; 3];
        }
        for r in col + 1..3 {
            let f = m[r][col] / m[col][col];
            for c in col..4 {
                m[r][c] -= f * m[col][c];
            }
        }
    }
    let mut x = [0f64; 3];
    for r in (0..3).rev() {
        let s: f64 = (r + 1..3).map(|c| m[r][c] * x[c]).sum();
        x[r] = (m[r][3] - s) / m[r][r];
    }
    x
}

/// Center each column, scale to unit variance (ddof=1), clip to ±scale_max.
fn scale_columns(x: &mut Mat<f32>, scale_max: f32) {
    let (n, g) = (x.nrows(), x.ncols());
    for j in 0..g {
        let mean: f64 = (0..n).map(|i| x[(i, j)] as f64).sum::<f64>() / n as f64;
        let var: f64 = (0..n).map(|i| (x[(i, j)] as f64 - mean).powi(2)).sum::<f64>() / (n as f64 - 1.0);
        let sd = var.sqrt();
        for i in 0..n {
            let z = if sd > 0.0 { (x[(i, j)] as f64 - mean) / sd } else { 0.0 };
            x[(i, j)] = z.clamp(-scale_max as f64, scale_max as f64) as f32;
        }
    }
}

/// Thin SVD PCA. Returns (scores n×k as row-major Vec of columns, explained variance ratio).
fn pca(x: &Mat<f32>, k: usize) -> (ndarray::Array2<f64>, Vec<f64>) {
    let n = x.nrows();
    let svd = x.thin_svd().expect("svd");
    let s = svd.S();
    let u = svd.U();
    let sv = s;
    let total: f64 = (0..sv.dim()).map(|i| (sv[i] as f64).powi(2)).sum();
    let mut scores = ndarray::Array2::<f64>::zeros((n, k));
    let mut ratio = Vec::with_capacity(k);
    for c in 0..k {
        // svd_flip (sklearn u-based): largest-|u| entry of each left singular vector is positive.
        let sign = {
            let mut bi = 0usize;
            for i in 0..u.nrows() {
                if (u[(i, c)] as f64).abs() > (u[(bi, c)] as f64).abs() {
                    bi = i;
                }
            }
            if u[(bi, c)] < 0.0 { -1.0 } else { 1.0 }
        };
        for i in 0..n {
            scores[[i, c]] = sign * u[(i, c)] as f64 * s[c] as f64;
        }
        ratio.push((s[c] as f64).powi(2) / total);
    }
    (scores, ratio)
}

