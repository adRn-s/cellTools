//! RNA scaling and PCA shared by scRNA-rs and scDoublet-rna-rs.

use faer::Mat;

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
