//! Store and sidecar I/O shared by `scDoublet-rna-rs` and `scDoublet-atac-rs`.

use crate::doublet::{histogram, threshold_minimum};
use anndata::data::{Data, DynCsrMatrix, SelectInfoElem, Selectable};
use anndata::{AnnData, AnnDataOp, ArrayData, ArrayElemOp, AxisArraysOp, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{NamedFrom, Series};
use std::io::Write;
use std::path::{Path, PathBuf};

pub enum Threshold {
    Auto,
    Expected,
    Fixed(f64),
}

pub fn parse_threshold(s: &str) -> Result<Threshold> {
    if s == "expected" {
        return Ok(Threshold::Expected);
    }
    if s == "auto" {
        return Ok(Threshold::Auto);
    }
    match s.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(Threshold::Fixed(v)),
        _ => bail!("invalid --threshold '{s}' (number, 'auto' or 'expected')"),
    }
}

/// The score cut-off: the user's number, or the minimum between the two modes of the simulated scores.
pub fn resolve_threshold(mode: &Threshold, obs: &[f64], sim: &[f64], rate: f64) -> Result<f64> {
    match mode {
        Threshold::Fixed(t) => Ok(*t),
        Threshold::Expected => expected_threshold(obs, rate),
        Threshold::Auto => threshold_minimum(sim).map_err(|e| {
            anyhow::anyhow!(
                "--threshold auto failed: {e}\n{}\nRe-run with a numeric --threshold, or check --expected-doublet-rate / --sim-ratio / --n-neighbors",
                score_summary(obs, sim)
            )
        }),
    }
}

pub fn sidecar(out: &Path, ext: &str) -> PathBuf {
    out.with_extension(ext)
}

pub fn into_csr_f32(d: DynCsrMatrix) -> Result<CsrMatrix<f32>> {
    Ok(match d {
        DynCsrMatrix::F32(m) => m,
        DynCsrMatrix::F64(m) => cast(&m, |v| v as f32),
        DynCsrMatrix::U32(m) => cast(&m, |v| v as f32),
        DynCsrMatrix::I32(m) => cast(&m, |v| v as f32),
        DynCsrMatrix::U64(m) => cast(&m, |v| v as f32),
        DynCsrMatrix::I64(m) => cast(&m, |v| v as f32),
        _ => bail!("unsupported matrix element type in Zarr"),
    })
}

fn cast<T: Copy + nalgebra_sparse::na::Scalar>(m: &CsrMatrix<T>, f: impl Fn(T) -> f32) -> CsrMatrix<f32> {
    let (off, cols, vals) = m.csr_data();
    CsrMatrix::try_from_csr_data(m.nrows(), m.ncols(), off.to_vec(), cols.to_vec(), vals.iter().map(|&v| f(v)).collect()).expect("valid CSR")
}

pub fn read_csr(elem_data: ArrayData, what: &str) -> Result<CsrMatrix<f32>> {
    let d: DynCsrMatrix = elem_data.try_into().map_err(|e| anyhow::anyhow!("{what}: not a CSR matrix ({e:?})"))?;
    into_csr_f32(d)
}

fn quantiles(v: &[f64]) -> String {
    let mut s: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
    if s.is_empty() {
        return "no scored cells".into();
    }
    s.sort_by(|a, b| a.total_cmp(b));
    let q = |p: f64| s[((s.len() - 1) as f64 * p).round() as usize];
    format!("min {:.4} q25 {:.4} median {:.4} q75 {:.4} q90 {:.4} q99 {:.4} max {:.4}", q(0.0), q(0.25), q(0.5), q(0.75), q(0.9), q(0.99), q(1.0))
}

pub fn score_summary(obs: &[f64], sim: &[f64]) -> String {
    let h = histogram(sim, 20, 0.0, 1.0);
    format!(
        "observed scores: {}\nsimulated scores: {}\nsimulated histogram (20 bins over [0,1]): {:?}",
        quantiles(obs),
        quantiles(sim),
        h
    )
}

pub fn write_scores_tsv(path: &Path, names: &[String], score: &[f64], pred: &[bool]) -> Result<()> {
    let mut f = std::io::BufWriter::new(std::fs::File::create(path).with_context(|| path.display().to_string())?);
    writeln!(f, "barcode\tdoublet_score\tpredicted_doublet")?;
    for i in 0..names.len() {
        writeln!(f, "{}\t{}\t{}", names[i], score[i], pred[i])?;
    }
    Ok(())
}

/// 50-bin histograms over [0,1] of observed and simulated scores (NaN scores skipped), plus the threshold.
pub fn write_hist_tsv(path: &Path, obs: &[f64], sim: &[f64], threshold: f64) -> Result<()> {
    const B: usize = 50;
    let obs: Vec<f64> = obs.iter().copied().filter(|x| x.is_finite()).collect();
    let (ho, hs) = (histogram(&obs, B, 0.0, 1.0), histogram(sim, B, 0.0, 1.0));
    let mut f = std::io::BufWriter::new(std::fs::File::create(path).with_context(|| path.display().to_string())?);
    writeln!(f, "# threshold={threshold}")?;
    writeln!(f, "bin_lo\tbin_hi\tn_observed\tn_simulated")?;
    for b in 0..B {
        writeln!(f, "{:.2}\t{:.2}\t{}\t{}", b as f64 / B as f64, (b + 1) as f64 / B as f64, ho[b], hs[b])?;
    }
    Ok(())
}

/// Write the cells `idx` of `ad` (X, layers, obsm, var, varm, varp, uns) to a fresh store with the
/// `doublet_score` / `predicted_doublet` obs columns appended. `obsp` is not carried over: a kNN
/// graph restricted to a cell subset is no longer a kNN graph (and scNeighbors' non-canonical
/// `*_distances` cannot be row-sliced), so it has to be recomputed on the kept cells.
pub fn write_subset(ad: &AnnData<Zarr>, idx: &[usize], path: &Path, score: &[f64], pred: &[bool]) -> Result<()> {
    crate::store::prepare_output(path)?;
    let sel = SelectInfoElem::from(idx);
    let full = SelectInfoElem::full();
    let rows = [sel.clone(), full.clone()];
    let out: AnnData<Zarr> = AnnData::new(path).with_context(|| format!("create {}", path.display()))?;
    out.set_n_obs(idx.len())?;
    out.set_n_vars(ad.n_vars())?;
    out.set_obs_names(ad.obs_names().select(&sel))?;
    let mut obs = Selectable::select_axis(&ad.read_obs()?, 0, &sel);
    obs.with_column(Series::new("doublet_score".into(), idx.iter().map(|&i| score[i]).collect::<Vec<f64>>()).into())?;
    obs.with_column(Series::new("predicted_doublet".into(), idx.iter().map(|&i| pred[i]).collect::<Vec<bool>>()).into())?;
    out.set_obs(obs)?;
    out.set_var_names(ad.var_names())?;
    out.set_var(ad.read_var()?)?;
    if let Some(x) = ad.x().slice::<ArrayData, _>(&rows)? {
        out.set_x(x)?;
    }
    out.set_obsm(ad.obsm().iter_item_slice::<ArrayData, _>(&rows))?;
    out.set_varm(ad.varm().iter_item_slice::<ArrayData, _>(&[full.clone(), full.clone()]))?;
    out.set_varp(ad.varp().iter_item_slice::<ArrayData, _>(&[full.clone(), full]))?;
    out.set_uns(ad.uns().iter_item::<Data>())?;
    out.set_layers(ad.layers().iter_item_slice::<ArrayData, _>(&rows))?;
    out.close()?;
    crate::store::drop_consolidated(path)?;
    Ok(())
}

/// Write both stores plus the two sidecars; shared tail of the doublet binaries.
/// Cells with a non-finite score (not scored) are kept.
pub fn write_outputs(ad: &AnnData<Zarr>, output: &Path, names: &[String], score: &[f64], sim: &[f64], threshold: f64, tool: &str) -> Result<()> {
    let n = names.len();
    let predicted: Vec<bool> = score.iter().map(|&s| s.is_finite() && s > threshold).collect();
    write_scores_tsv(&sidecar(output, "doublet_scores.tsv"), names, score, &predicted)?;
    write_hist_tsv(&sidecar(output, "doublet_hist.tsv"), score, sim, threshold)?;
    let graphs = ad.obsp().keys();
    if !graphs.is_empty() {
        eprintln!("{tool}: warning: obsp {:?} not carried to the outputs (graphs over a cell subset are stale); rerun scNeighbors on the kept store", graphs);
    }
    let kept: Vec<usize> = (0..n).filter(|&i| !predicted[i]).collect();
    let removed: Vec<usize> = (0..n).filter(|&i| predicted[i]).collect();
    let doublets_out = sidecar(output, "doublets.zarr");
    write_subset(ad, &kept, output, score, &predicted)?;
    write_subset(ad, &removed, &doublets_out, score, &predicted)?;
    if removed.is_empty() {
        eprintln!("{tool}: no doublets predicted; {} is a valid store with zero cells", doublets_out.display());
    }
    Ok(())
}

/// Cut-off that flags the top `rate` fraction of the finite scores (ties at the cut are not flagged).
pub fn expected_threshold(obs: &[f64], rate: f64) -> Result<f64> {
    let mut s: Vec<f64> = obs.iter().copied().filter(|x| x.is_finite()).collect();
    let m = (rate * s.len() as f64).round() as usize;
    if m == 0 || m >= s.len() {
        bail!("--threshold expected: rate {rate} of {} scored cells flags {m} cells", s.len());
    }
    s.sort_by(|a, b| b.total_cmp(a));
    Ok(s[m])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expected_threshold_flags_top_fraction() {
        let s: Vec<f64> = (0..100).map(|i| i as f64 / 100.0).collect();
        let t = expected_threshold(&s, 0.06).unwrap();
        assert_eq!(s.iter().filter(|&&x| x > t).count(), 6);
        assert!(expected_threshold(&s, 0.001).is_err());
    }
}
