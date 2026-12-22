//! RNA scaling and PCA shared by cellRNA-rs and cellDoublet-rna-rs.

use crate::matrix_io::read_matrix;
use anyhow::Result;
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use std::path::Path;

/// Center each column, scale to unit variance (ddof=1), clip to ±scale_max.
pub fn scale_columns(x: &mut Mat<f32>, scale_max: f32) {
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

/// Per-column (mean, sd with ddof=1) exactly as `scale_columns` computes them.
pub fn column_mean_sd(x: &Mat<f32>) -> Vec<(f64, f64)> {
    let (n, g) = (x.nrows(), x.ncols());
    (0..g)
        .map(|j| {
            let mean: f64 = (0..n).map(|i| x[(i, j)] as f64).sum::<f64>() / n as f64;
            let var: f64 = (0..n).map(|i| (x[(i, j)] as f64 - mean).powi(2)).sum::<f64>() / (n as f64 - 1.0);
            (mean, var.sqrt())
        })
        .collect()
}

/// One scaled value: z-score with `scale_columns` semantics (sd 0 -> 0), clipped to ±scale_max.
pub fn scale_value(v: f64, mean: f64, sd: f64, scale_max: f64) -> f64 {
    let z = if sd > 0.0 { (v - mean) / sd } else { 0.0 };
    z.clamp(-scale_max, scale_max)
}

/// PCA fit: observed-cell scores, explained variance ratio and loadings (g × k, same sign
/// convention as the scores) so new rows can be projected with `row · components`.
pub struct PcaFit {
    pub scores: ndarray::Array2<f64>,
    pub ratio: Vec<f64>,
    pub components: ndarray::Array2<f64>,
}

/// Thin SVD PCA. Returns (scores n×k, explained variance ratio).
pub fn pca(x: &Mat<f32>, k: usize) -> (ndarray::Array2<f64>, Vec<f64>) {
    let f = pca_fit(x, k);
    (f.scores, f.ratio)
}

pub fn pca_fit(x: &Mat<f32>, k: usize) -> PcaFit {
    let n = x.nrows();
    let g = x.ncols();
    let svd = x.thin_svd().expect("svd");
    let s = svd.S();
    let u = svd.U();
    let v = svd.V();
    let sv = s;
    let total: f64 = (0..sv.dim()).map(|i| (sv[i] as f64).powi(2)).sum();
    let mut scores = ndarray::Array2::<f64>::zeros((n, k));
    let mut components = ndarray::Array2::<f64>::zeros((g, k));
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
        for j in 0..g {
            components[[j, c]] = sign * v[(j, c)] as f64;
        }
        ratio.push((s[c] as f64).powi(2) / total);
    }
    PcaFit { scores, ratio, components }
}

/// Gene Expression features of a 10x h5, shared by cellQC-rna-rs and cellRNA-rs so both see the same cells x genes.
pub struct Gex {
    /// cells x genes
    pub counts: CsrMatrix<u32>,
    pub barcodes: Vec<String>,
    pub gene_ids: Vec<String>,
    pub gene_names: Vec<String>,
}

pub fn read_gex(path: &Path) -> Result<Gex> {
    let m = read_matrix(path)?;
    let keep: Vec<bool> = m.feature_types.iter().map(|t| t == "Gene Expression").collect();
    let pick = |v: &[String]| -> Vec<String> { v.iter().zip(&keep).filter(|(_, k)| **k).map(|(g, _)| g.clone()).collect() };
    Ok(Gex { counts: filter_genes_by_mask(&m.counts, &keep), gene_ids: pick(&m.gene_ids), gene_names: pick(&m.gene_names), barcodes: m.barcodes })
}

pub fn filter_genes_by_mask(m: &CsrMatrix<u32>, keep: &[bool]) -> CsrMatrix<u32> {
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

/// Per-cell QC of a cellQC-rna run: the metrics, the gate and the thresholds that made it.
pub struct RnaQc<'a> {
    pub total: &'a [f64],
    pub n_genes: &'a [usize],
    pub pct_mt: &'a [f64],
    /// log10(n_genes) / log10(total_counts), 0 when total_counts <= 1.
    pub complexity: &'a [f64],
    pub pass: &'a [bool],
    /// Resolved `--min-genes` (a number even when it was `auto`).
    pub min_genes: f64,
    pub max_pct_mt: f64,
    pub mt_prefix: &'a str,
    /// Applied thresholds of the optional gates that were given (`max_genes`, ...), stored as `uns/qc_<name>`.
    pub extra: Vec<(&'static str, f64)>,
}

/// The cellQC-rna store: raw counts of every cell in `X` (u32), `obs` total_counts, n_genes_by_counts,
/// pct_counts_mt, complexity and the gate `pass_qc`, `var` gene_ids, and the thresholds in `uns/qc_*`. One bundle that
/// cellRNA reads on its own, so counts and gate cannot be paired with the wrong file.
pub fn write_qc_store(path: &Path, m: &Gex, qc: &RnaQc) -> Result<()> {
    use anndata::data::{DataFrameIndex, DynCsrMatrix};
    use anndata::{AnnData, AnnDataOp, ArrayData, ElemCollectionOp};
    use anndata_zarr::Zarr;
    use anyhow::Context;
    use polars::prelude::{DataFrame, NamedFrom, Series};
    let (n, g) = (m.counts.nrows(), m.counts.ncols());
    crate::store::prepare_output(path)?;
    let ad: AnnData<Zarr> = AnnData::new(path).context("create zarr")?;
    ad.set_x(ArrayData::from(DynCsrMatrix::from(m.counts.clone())))?;
    ad.set_obs_names(DataFrameIndex::from(m.barcodes.clone()))?;
    ad.set_var_names(DataFrameIndex::from(m.gene_names.clone()))?;
    let obs_cols: Vec<polars::prelude::Column> = vec![
        Series::new("total_counts".into(), qc.total.to_vec()).into(),
        Series::new("n_genes_by_counts".into(), qc.n_genes.iter().map(|&x| x as u64).collect::<Vec<_>>()).into(),
        Series::new("pct_counts_mt".into(), qc.pct_mt.to_vec()).into(),
        Series::new("complexity".into(), qc.complexity.to_vec()).into(),
        Series::new("pass_qc".into(), qc.pass.to_vec()).into(),
    ];
    ad.set_obs(DataFrame::new(n, obs_cols)?)?;
    ad.set_var(DataFrame::new(g, vec![Series::new("gene_ids".into(), m.gene_ids.clone()).into()])?)?;
    let uns = ad.uns();
    uns.add("qc_min_genes", qc.min_genes)?;
    uns.add("qc_max_pct_mt", qc.max_pct_mt)?;
    uns.add("qc_mt_prefix", qc.mt_prefix.to_string())?;
    for (name, v) in &qc.extra {
        uns.add(&format!("qc_{name}"), *v)?;
    }
    ad.close()?;
    crate::store::drop_consolidated(path)?;
    Ok(())
}

/// Reads a cellQC-rna store back: the counts, `pct_counts_mt` and `pass_qc` (per cell, store order).
pub fn read_qc_store(path: &Path) -> Result<(Gex, Vec<f64>, Vec<bool>)> {
    use anndata::data::DynCsrMatrix;
    use anndata::{AnnData, AnnDataOp, Backend};
    use anndata_zarr::Zarr;
    use anyhow::{bail, Context};
    use polars::prelude::DataType;
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open(path).with_context(|| format!("open {}", path.display()))?).context("open AnnData")?;
    let barcodes = ad.obs_names().into_vec();
    let gene_names = ad.var_names().into_vec();
    let obs = ad.read_obs()?;
    let var = ad.read_var()?;
    let hint = |c: &str| format!("{}: obs column '{c}' missing (not a cellQC-rna store?)", path.display());
    let pct_mt: Vec<f64> = obs.column("pct_counts_mt").with_context(|| hint("pct_counts_mt"))?.cast(&DataType::Float64)?.f64()?.into_iter().map(|v| v.unwrap_or(f64::NAN)).collect();
    let pass: Vec<bool> = obs.column("pass_qc").with_context(|| hint("pass_qc"))?.cast(&DataType::Boolean)?.bool()?.into_iter().map(|v| v.unwrap_or(false)).collect();
    let gene_ids: Vec<String> = match var.column("gene_ids") {
        Ok(c) => c.str()?.into_iter().map(|v| v.unwrap_or("").to_string()).collect(),
        Err(_) => gene_names.clone(),
    };
    let data = {
        let mut guard = ad.get_x().lock();
        guard.as_mut().context("X missing")?.data().context("read X")?
    };
    let d: DynCsrMatrix = data.try_into().map_err(|e| anyhow::anyhow!("X: not a CSR matrix ({e:?})"))?;
    let counts: CsrMatrix<u32> = match d {
        DynCsrMatrix::U32(m) => m,
        DynCsrMatrix::U64(m) => retype(m, |v| v as u32)?,
        DynCsrMatrix::I32(m) => retype(m, |v| v.max(0) as u32)?,
        DynCsrMatrix::F32(m) => retype(m, |v| v.round().max(0.0) as u32)?,
        DynCsrMatrix::F64(m) => retype(m, |v| v.round().max(0.0) as u32)?,
        _ => bail!("{}: unsupported X type (cellQC-rna writes u32 counts)", path.display()),
    };
    if counts.nrows() != barcodes.len() || counts.ncols() != gene_names.len() || pct_mt.len() != barcodes.len() {
        bail!("{}: X, obs and var disagree in shape", path.display());
    }
    Ok((Gex { counts, barcodes, gene_ids, gene_names }, pct_mt, pass))
}

fn retype<T: Copy>(m: CsrMatrix<T>, conv: impl Fn(T) -> u32) -> Result<CsrMatrix<u32>> {
    let (nrows, ncols) = (m.nrows(), m.ncols());
    let (offsets, cols, vals) = m.disassemble();
    CsrMatrix::try_from_csr_data(nrows, ncols, offsets, cols, vals.into_iter().map(conv).collect()).map_err(|e| anyhow::anyhow!("{e:?}"))
}
