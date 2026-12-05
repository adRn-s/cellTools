//! RNA scaling and PCA shared by scRNA-rs and scDoublet-rna-rs.

use crate::h5::read_10x_h5;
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

/// Gene Expression features of a 10x h5, shared by scQC-rna-rs and scRNA-rs so both see the same cells x genes.
pub struct Gex {
    /// cells x genes
    pub counts: CsrMatrix<u32>,
    pub barcodes: Vec<String>,
    pub gene_ids: Vec<String>,
    pub gene_names: Vec<String>,
}

pub fn read_gex(path: &Path) -> Result<Gex> {
    let m = read_10x_h5(path)?;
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
