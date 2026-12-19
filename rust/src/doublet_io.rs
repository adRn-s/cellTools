//! Store and sidecar I/O shared by `cellDoublet-rna-rs` and `cellDoublet-atac-rs`.

use crate::doublet::{histogram, threshold_minimum, KCriterion};
use anndata::data::{Data, DynCsrMatrix, SelectInfoElem, Selectable};
use anndata::{AnnData, AnnDataOp, ArrayData, ArrayElemOp, AxisArraysOp, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{NamedFrom, Series};
use std::io::Write;
use std::path::{Path, PathBuf};

pub enum Threshold {
    /// Histogram valley of the simulated scores; the expected-rate cut when there is no valley.
    Auto,
    /// Histogram valley only: fail when the simulated scores are not bimodal.
    Valley,
    Expected,
    /// The top fraction of observed scores given by a label-free rate estimate (see `estimate_rate`); never below the expected rate.
    Estimate,
    Fixed(f64),
}

pub fn parse_threshold(s: &str) -> Result<Threshold> {
    match s {
        "expected" => return Ok(Threshold::Expected),
        "auto" => return Ok(Threshold::Auto),
        "estimate" => return Ok(Threshold::Estimate),
        "valley" => return Ok(Threshold::Valley),
        _ => {}
    }
    match s.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(Threshold::Fixed(v)),
        _ => bail!("invalid --threshold '{s}' (number, 'auto', 'valley', 'expected' or 'estimate')"),
    }
}

/// The score cut-off and the rule that produced it: the user's number, the minimum between the two modes of the
/// simulated scores, or the top `rate` fraction of the observed scores. `auto` takes the valley and, when the
/// simulated scores have none, falls back to the expected rate with a note on stderr.
pub fn resolve_threshold(mode: &Threshold, obs: &[f64], sim: &[f64], rate: f64, tool: &str) -> Result<(f64, &'static str)> {
    match mode {
        Threshold::Fixed(t) => Ok((*t, "user")),
        Threshold::Expected => Ok((expected_threshold(obs, rate)?, "expected rate")),
        Threshold::Estimate => {
            let est = estimate_rate(obs, sim, rate);
            let used = est.unwrap_or(rate);
            let t = expected_threshold(obs, used)?;
            match est {
                Some(r) => eprintln!("{tool}: --threshold estimate: estimated doublet rate {:.1}% (2 x the fraction of observed scores above the median simulated score, never below --expected-doublet-rate {:.1}%); cut-off {t:.4}. A heuristic: a known loading rate is better (--threshold expected --expected-doublet-rate R).", 100.0 * r, 100.0 * rate),
                None => eprintln!("{tool}: NOTE --threshold estimate: the estimate was unavailable or above {:.0}%, which means the observed scores sit above the simulated doublets (sparse library?), so --expected-doublet-rate {:.1}% was used; cut-off {t:.4}.", 100.0 * RATE_CAP, 100.0 * rate),
            }
            Ok((t, if est.is_some() { "estimated rate" } else { "estimate unusable: expected rate" }))
        }
        Threshold::Valley => threshold_minimum(sim).map(|t| (t, "valley")).map_err(|e| {
            anyhow::anyhow!(
                "--threshold valley failed: {e}\n{}\nUse --threshold auto (falls back to the expected rate), a numeric --threshold, or check --expected-doublet-rate / --sim-ratio / --n-neighbors",
                score_summary(obs, sim)
            )
        }),
        Threshold::Auto => match threshold_minimum(sim) {
            Ok(t) => Ok((t, "auto: valley")),
            Err(e) => {
                let t = expected_threshold(obs, rate).map_err(|e2| anyhow::anyhow!("--threshold auto: no valley ({e}) and the expected-rate fallback failed: {e2}\n{}", score_summary(obs, sim)))?;
                eprintln!(
                    "{tool}: NOTE --threshold auto: no valley in the simulated scores ({e}); FELL BACK to the expected-doublet-rate rule (top {:.2}% of observed scores, cut-off {t:.4}). Use --threshold valley to fail instead, or a number to set it.",
                    100.0 * rate
                );
                Ok((t, "auto: expected-rate fallback, no valley"))
            }
        },
    }
}

/// How many neighbours the kNN scoring uses (before the simulated-ratio adjustment).
#[derive(Debug, PartialEq)]
pub enum Neighbors {
    /// Scrublet's `round(0.5 sqrt(n))`.
    Default,
    /// The best of a small grid around the default, by observed-vs-simulated separation.
    Auto,
    Fixed(usize),
}

pub fn parse_neighbors(s: Option<&str>) -> Result<Neighbors> {
    match s {
        None | Some("default") => Ok(Neighbors::Default),
        Some("auto") => Ok(Neighbors::Auto),
        Some(v) => match v.parse::<usize>() {
            Ok(k) if k >= 1 => Ok(Neighbors::Fixed(k)),
            _ => bail!("invalid --n-neighbors '{v}' (positive integer or 'auto')"),
        },
    }
}

/// kNN over the stacked `[observed; simulated]` embedding and the Scrublet scores. Returns
/// `(k, k_adjusted, observed scores, simulated scores)`; for `Neighbors::Auto` one wide kNN serves the whole grid
/// and the choice is logged on stderr. Deterministic: the embedding is, and so are the grid and the tie rule.
pub fn neighbor_scores(emb: &faer::Mat<f32>, n_obs: usize, rho: f64, spec: &Neighbors, crit: KCriterion, threads: usize, tool: &str) -> Result<(usize, usize, Vec<f64>, Vec<f64>)> {
    use crate::doublet::{adjusted_k, choose_k, choose_k_likelihood, default_n_neighbors, k_grid, knn_scores, knn_scores_k};
    let n_sim = emb.nrows() - n_obs;
    let k0 = default_n_neighbors(n_obs);
    let feasible = |k: usize| k >= 1 && adjusted_k(k, n_obs, n_sim) < emb.nrows();
    if let Neighbors::Auto = spec {
        let grid = k_grid(k0, n_obs, n_sim);
        if !feasible(k0) || grid.is_empty() {
            bail!("--n-neighbors auto: default k={k0} is too large for {n_obs} observed + {n_sim} simulated cells");
        }
        let (k, label, table, scores) = if crit == KCriterion::Auc {
            // Hold out the second half of the simulated doublets: one wide kNN over everything serves the whole grid
            // (rows are sorted by distance and held-out neighbours are skipped), then a second one at the chosen k
            // scores with every simulated doublet.
            let n_ref = n_sim / 2;
            let kmax_ref = adjusted_k(*grid.last().unwrap(), n_obs, n_ref);
            let width = (((kmax_ref as f64) * (emb.nrows() as f64 / (n_obs + n_ref) as f64) * 1.3).ceil() as usize + 5).min(emb.nrows() - 1);
            let knn = crate::graph::knn_exact(emb, width, threads);
            let (k, table) = choose_k(&knn, n_obs, n_ref, rho, &grid, k0);
            let scores = knn_scores(&crate::graph::knn_exact(emb, adjusted_k(k, n_obs, n_sim), threads), n_obs, rho);
            (k, "held-out AUC", table, scores)
        } else {
            // One kNN at the widest candidate serves the grid and the final scores.
            let knn = crate::graph::knn_exact(emb, adjusted_k(*grid.last().unwrap(), n_obs, n_sim), threads);
            let (k, table) = choose_k_likelihood(&knn, n_obs, &grid, k0, crit, 1.0);
            let scores = knn_scores_k(&knn, n_obs, rho, adjusted_k(k, n_obs, n_sim));
            (k, match crit { KCriterion::Logloss => "leave-one-out log-loss", KCriterion::Aic => "AIC", _ => "BIC" }, table, scores)
        };
        let t: Vec<String> = table.iter().map(|(k, a)| format!("k={k}: {a:.4}")).collect();
        eprintln!("{tool}: --n-neighbors auto ({label}): {}; chose k={k} (Scrublet default {k0})", t.join(", "));
        if grid.len() > 1 && (k == grid[0] || k == *grid.last().unwrap()) && k != k0 {
            eprintln!("{tool}: NOTE --n-neighbors auto: k={k} is at the edge of the grid {grid:?}, the criterion is still improving there; the search is bounded around the default on purpose");
        }
        return Ok((k, adjusted_k(k, n_obs, n_sim), scores.0, scores.1));
    }
    let k = match spec {
        Neighbors::Fixed(k) => *k,
        _ => k0,
    };
    let k_adj = adjusted_k(k, n_obs, n_sim);
    if !feasible(k) {
        bail!("--n-neighbors {k} (adjusted {k_adj}) is too large for {n_obs} observed + {n_sim} simulated cells");
    }
    let knn = crate::graph::knn_exact(emb, k_adj, threads);
    let (o, s) = knn_scores(&knn, n_obs, rho);
    Ok((k, k_adj, o, s))
}

/// Simulated doublets per observed cell.
#[derive(Debug, PartialEq)]
pub enum SimRatio {
    /// Smallest ratio (1 to 4) at which the scores reach the reliability target, by split halves.
    Auto,
    Fixed(f64),
}

pub fn parse_sim_ratio(s: &str) -> Result<SimRatio> {
    if s == "auto" {
        return Ok(SimRatio::Auto);
    }
    match s.parse::<f64>() {
        Ok(v) if v > 0.0 && v.is_finite() => Ok(SimRatio::Fixed(v)),
        _ => bail!("invalid --sim-ratio '{s}' (positive number or 'auto')"),
    }
}

/// `--sim-ratio auto` on an embedding stacked `[observed; simulated at ratio 1]`: the observed cells are scored twice,
/// against the observed cells plus each half of the simulated doublets (default k), the two score vectors are
/// compared by Spearman correlation, and the Spearman-Brown prophecy gives the ratio at which the scores would reach
/// reliability `target`. Returns `(ratio clamped to [1, 4] and rounded up to 0.5, split-half correlation)`.
pub fn auto_sim_ratio(emb: &faer::Mat<f32>, n_obs: usize, rho: f64, target: f64, threads: usize) -> (f64, f64) {
    use crate::doublet::{adjusted_k, default_n_neighbors, knn_scores, prophecy_ratio, spearman};
    let half = (emb.nrows() - n_obs) / 2;
    let k_adj = adjusted_k(default_n_neighbors(n_obs), n_obs, half);
    let sub = |lo: usize| faer::Mat::<f32>::from_fn(n_obs + half, emb.ncols(), |i, c| if i < n_obs { emb[(i, c)] } else { emb[(lo + i - n_obs, c)] });
    let score = |m: &faer::Mat<f32>| knn_scores(&crate::graph::knn_exact(m, k_adj.min(m.nrows() - 1), threads), n_obs, rho).0;
    let (a, b) = (score(&sub(n_obs)), score(&sub(n_obs + half)));
    let rel = spearman(&a, &b);
    let r = prophecy_ratio(rel, half as f64 / n_obs as f64, target);
    let r = if r.is_finite() { r.clamp(1.0, 4.0) } else { 4.0 };
    ((r * 2.0).ceil() / 2.0, rel)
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
/// graph restricted to a cell subset is no longer a kNN graph (and cellNeighbors' non-canonical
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
        eprintln!("{tool}: warning: obsp {:?} not carried to the outputs (graphs over a cell subset are stale); rerun cellNeighbors on the kept store", graphs);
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

/// Upper bound of the label-free rate estimate.
pub const RATE_CAP: f64 = 0.35;

/// Label-free doublet-rate estimate (Scrublet-style): half of the simulated doublets score above their median, so about `2 x` the
/// fraction of observed cells above it are doublet-like. Never below `floor` (the user's `--expected-doublet-rate`). `None` when
/// there are no scores or the estimate exceeds `RATE_CAP`: then the observed scores sit above the simulated ones (sparse libraries,
/// SHARE-seq 3T3/brain/lung give 0.4-2.7), which is not a doublet signal. It does over-call on stores without doublets (toy unimodal
/// store: 32%), hence it is opt-in (docs/benchmarks/doublet_validation.md).
pub fn estimate_rate(obs: &[f64], sim: &[f64], floor: f64) -> Option<f64> {
    let mut s: Vec<f64> = sim.iter().copied().filter(|x| x.is_finite()).collect();
    let o: Vec<f64> = obs.iter().copied().filter(|x| x.is_finite()).collect();
    if s.is_empty() || o.is_empty() {
        return None;
    }
    s.sort_by(|a, b| a.total_cmp(b));
    let med = if s.len() % 2 == 1 { s[s.len() / 2] } else { 0.5 * (s[s.len() / 2 - 1] + s[s.len() / 2]) };
    let raw = 2.0 * o.iter().filter(|&&x| x > med).count() as f64 / o.len() as f64;
    if raw > RATE_CAP {
        return None;
    }
    Some(raw.max(floor))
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

/// Feature matrix of the classifier score, row-major `rows x d`: the fraction of simulated cells among the first `ks[i]` neighbours (clamped
/// to the `knn.k` neighbours available), ln of the library size `lib[r]` (left out when `use_lib` is false), and the first `n_pc` PCs of `emb`.
/// Rows `>= n` are simulated cells.
pub fn classifier_features(knn: &crate::graph::Knn, n: usize, ks: &[usize], lib: &[f64], emb: &faer::Mat<f32>, n_pc: usize, use_lib: bool) -> (Vec<f32>, usize) {
    let rows = emb.nrows();
    let d = ks.len() + usize::from(use_lib) + n_pc;
    let mut x = vec![0f32; rows * d];
    for r in 0..rows {
        let nb = &knn.idx[r * knn.k..(r + 1) * knn.k];
        let mut sims = 0usize;
        let mut at = 0;
        for (j, &q) in nb.iter().enumerate() {
            sims += usize::from(q as usize >= n);
            while at < ks.len() && j + 1 == ks[at].min(knn.k) {
                x[r * d + at] = sims as f32 / (j + 1) as f32;
                at += 1;
            }
        }
        let mut c = ks.len();
        if use_lib {
            x[r * d + c] = lib[r].max(1.0).ln() as f32;
            c += 1;
        }
        for p in 0..n_pc {
            x[r * d + c + p] = emb[(r, p)];
        }
    }
    (x, d)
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

    #[test]
    fn estimate_rate_doubles_fraction_above_sim_median() {
        let sim: Vec<f64> = (0..1000).map(|i| i as f64 / 1000.0).collect(); // median 0.4995
        let obs: Vec<f64> = (0..100).map(|i| if i < 10 { 0.9 + i as f64 * 0.001 } else { i as f64 * 0.001 }).collect();
        assert!((estimate_rate(&obs, &sim, 0.06).unwrap() - 0.2).abs() < 1e-9);
        assert_eq!(estimate_rate(&obs, &sim, 0.25).unwrap(), 0.25);
        assert!(estimate_rate(&vec![0.9; 100], &sim, 0.06).is_none());
        assert!(estimate_rate(&[], &sim, 0.06).is_none());
        let (t, rule) = resolve_threshold(&Threshold::Estimate, &obs, &sim, 0.06, "t").unwrap();
        assert_eq!(obs.iter().filter(|&&x| x > t).count(), 20);
        assert_eq!(rule, "estimated rate");
        let (t, rule) = resolve_threshold(&Threshold::Estimate, &vec![0.9; 100].iter().enumerate().map(|(i, v)| v + i as f64 * 1e-4).collect::<Vec<_>>(), &sim, 0.06, "t").unwrap();
        assert!(t > 0.9 && rule.contains("unusable"), "{t} {rule}");
        assert!(matches!(parse_threshold("estimate").unwrap(), Threshold::Estimate));
    }

    fn bimodal() -> Vec<f64> {
        (0..400).map(|i| if i < 300 { 0.1 + (i % 10) as f64 * 0.01 } else { 0.8 + (i % 10) as f64 * 0.01 }).collect()
    }

    #[test]
    fn auto_uses_valley_when_there_is_one() {
        let sim = bimodal();
        let obs: Vec<f64> = (0..100).map(|i| i as f64 / 100.0).collect();
        let (t, rule) = resolve_threshold(&Threshold::Auto, &obs, &sim, 0.06, "t").unwrap();
        assert!(t > 0.2 && t < 0.8, "{t}");
        assert_eq!(rule, "auto: valley");
    }

    #[test]
    fn auto_falls_back_to_expected_but_valley_fails() {
        let sim = vec![0.3; 200]; // constant: no valley
        let obs: Vec<f64> = (0..100).map(|i| i as f64 / 100.0).collect();
        let (t, rule) = resolve_threshold(&Threshold::Auto, &obs, &sim, 0.06, "t").unwrap();
        assert_eq!(obs.iter().filter(|&&x| x > t).count(), 6);
        assert!(rule.contains("fallback"), "{rule}");
        let e = resolve_threshold(&Threshold::Valley, &obs, &sim, 0.06, "t").unwrap_err().to_string();
        assert!(e.contains("--threshold valley failed"), "{e}");
        assert_eq!(resolve_threshold(&Threshold::Fixed(0.5), &obs, &sim, 0.06, "t").unwrap().0, 0.5);
    }

    #[test]
    fn threshold_and_neighbor_parsing() {
        assert!(matches!(parse_threshold("valley").unwrap(), Threshold::Valley));
        assert!(matches!(parse_threshold("auto").unwrap(), Threshold::Auto));
        assert!(matches!(parse_threshold("0.25").unwrap(), Threshold::Fixed(_)));
        assert!(parse_threshold("bogus").is_err());
        assert_eq!(parse_neighbors(None).unwrap(), Neighbors::Default);
        assert_eq!(parse_neighbors(Some("auto")).unwrap(), Neighbors::Auto);
        assert_eq!(parse_neighbors(Some("17")).unwrap(), Neighbors::Fixed(17));
        assert!(parse_neighbors(Some("0")).is_err());
        assert!(parse_neighbors(Some("x")).is_err());
    }

    #[test]
    fn sim_ratio_parsing() {
        assert_eq!(parse_sim_ratio("auto").unwrap(), SimRatio::Auto);
        assert_eq!(parse_sim_ratio("2.5").unwrap(), SimRatio::Fixed(2.5));
        for bad in ["0", "-1", "nan", "lots"] {
            assert!(parse_sim_ratio(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn classifier_features_layout() {
        // 3 observed cells (0..3), 2 simulated (3, 4); 4 neighbours per row; ks 8 and 9 both clamp to the 4 available
        let idx: Vec<u32> = vec![3, 4, 1, 2, /**/ 0, 2, 3, 4, /**/ 3, 0, 1, 4, /**/ 4, 0, 1, 2, /**/ 3, 0, 1, 2];
        let knn = crate::graph::Knn { idx, dist: vec![0.0; 20], k: 4 };
        let lib = [100.0, 0.0, 10.0, 110.0, 10.0];
        let emb = faer::Mat::<f32>::from_fn(5, 2, |r, c| (10 * r + c) as f32);
        let ks = [2usize, 8, 9];
        let (x, d) = classifier_features(&knn, 3, &ks, &lib, &emb, 2, true);
        assert_eq!(d, 6);
        let row = |r: usize| &x[r * d..(r + 1) * d];
        // simulated share of the first 2 / first 4 neighbours; a clamped k fills every column that maps to it
        assert_eq!(&row(0)[..3], &[1.0, 0.5, 0.5]);
        assert_eq!(&row(1)[..3], &[0.0, 0.5, 0.5]);
        assert_eq!(&row(3)[..3], &[0.5, 0.25, 0.25]);
        // ln library size, floored at 1 count (ln 1 = 0); simulated rows use the lib passed for them
        assert!((row(0)[3] - 100f32.ln()).abs() < 1e-6);
        assert_eq!(row(1)[3], 0.0);
        assert!((row(3)[3] - 110f32.ln()).abs() < 1e-6);
        // PCs are copied from the embedding row
        assert_eq!(&row(2)[4..], &[20.0, 21.0]);
        // without the library size the column is gone and the PCs shift left
        let (y, dy) = classifier_features(&knn, 3, &ks, &lib, &emb, 2, false);
        assert_eq!(dy, 5);
        assert_eq!(&y[2 * dy..3 * dy], &[0.5, 0.5, 0.5, 20.0, 21.0]);
    }
}
