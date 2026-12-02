//! scDoublet-rs: Scrublet-style doublet detection on an scRNA-rs AnnData Zarr.
//!
//! Simulates doublets by summing raw counts of random cell pairs, normalises them like the store
//! (log1p(counts / total * target_sum)), scales with the observed cells' HVG statistics, projects
//! them into a PCA fitted on the observed cells, and scores every observed cell by the fraction of
//! simulated neighbours (Scrublet's Bayesian adjustment). Cells above the threshold are written to
//! `<output>.doublets.zarr`, the rest to `<output>`.

use anndata::data::{Data, DynCsrMatrix, SelectInfoElem, Selectable};
use anndata::{AnnData, AnnDataOp, ArrayData, ArrayElemOp, AxisArraysOp, Backend, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use celltools_graph::doublet::{
    adjusted_k, default_n_neighbors, histogram, knn_scores, simulate_pairs, threshold_minimum,
};
use celltools_graph::graph::knn_exact;
use celltools_graph::rna_core::{column_mean_sd, pca_fit, scale_columns, scale_value};
use clap::Parser;
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{NamedFrom, Series};
use rayon::prelude::*;
use std::io::Write;
use std::path::{Path, PathBuf};

#[derive(Parser, Debug)]
#[command(
    name = "scDoublet",
    about = "Scrublet-style doublet detection on an scRNA AnnData Zarr",
    long_about = "Scrublet-style doublet detection on an scRNA AnnData Zarr (needs layers/counts, \
var/highly_variable and X = log1p(counts / total * target_sum), as written by scRNA).\n\n\
Writes <output> (kept cells), <output stem>.doublets.zarr (removed cells; always written), \
<output stem>.doublet_scores.tsv (all cells) and <output stem>.doublet_hist.tsv (score histograms)."
)]
struct Args {
    #[arg(short, long, help = "input AnnData zarr written by scRNA")]
    input: PathBuf,
    #[arg(short, long, help = "output zarr with the kept cells; sidecars use its stem (x.zarr -> x.doublets.zarr, x.doublet_scores.tsv)")]
    output: PathBuf,
    /// Simulated doublets per observed cell.
    #[arg(long, default_value_t = 2.0)]
    sim_ratio: f64,
    /// Expected fraction of doublets among the observed cells (Scrublet's expected_doublet_rate).
    #[arg(long, default_value_t = 0.06)]
    expected_doublet_rate: f64,
    /// Neighbours per observed cell before the simulated-ratio adjustment [default: round(0.5*sqrt(n_cells))].
    #[arg(long)]
    n_neighbors: Option<usize>,
    /// Doublet score cut-off: "auto" (histogram minimum between the two modes of the simulated
    /// scores; fails if they are not bimodal) or a number. Cells with score > threshold are doublets.
    #[arg(long, default_value = "auto")]
    threshold: String,
    #[arg(long, default_value_t = 30, help = "principal components for the kNN space")]
    n_pcs: usize,
    #[arg(long, help = "normalisation target sum of the store [default: inferred from X and layers/counts]")]
    target_sum: Option<f64>,
    #[arg(long, default_value_t = 10.0)]
    scale_max: f64,
    #[arg(long, default_value_t = 0, help = "seed for the doublet pair simulation")]
    seed: u64,
    #[arg(short = 'p', long, default_value_t = 4)]
    threads: usize,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scDoublet: {e:#}");
        std::process::exit(1);
    }
}

enum Threshold {
    Auto,
    Fixed(f64),
}

fn parse_threshold(s: &str) -> Result<Threshold> {
    if s == "auto" {
        return Ok(Threshold::Auto);
    }
    match s.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(Threshold::Fixed(v)),
        _ => bail!("invalid --threshold '{s}' (number or 'auto')"),
    }
}

fn sidecar(out: &Path, ext: &str) -> PathBuf {
    out.with_extension(ext)
}

fn into_csr_f32(d: DynCsrMatrix) -> Result<CsrMatrix<f32>> {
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

fn read_csr(elem_data: ArrayData, what: &str) -> Result<CsrMatrix<f32>> {
    let d: DynCsrMatrix = elem_data.try_into().map_err(|e| anyhow::anyhow!("{what}: not a CSR matrix ({e:?})"))?;
    into_csr_f32(d)
}

fn run() -> Result<()> {
    let a = Args::parse();
    if !(a.sim_ratio > 0.0 && a.sim_ratio.is_finite()) {
        bail!("--sim-ratio must be > 0 (got {})", a.sim_ratio);
    }
    if !(a.expected_doublet_rate > 0.0 && a.expected_doublet_rate < 1.0) {
        bail!("--expected-doublet-rate must be in (0, 1) (got {})", a.expected_doublet_rate);
    }
    let thr_mode = parse_threshold(&a.threshold)?;
    let doublets_out = sidecar(&a.output, "doublets.zarr");
    if [&a.output, &doublets_out].iter().any(|p| p.as_path() == a.input.as_path()) {
        bail!("--input must differ from the output stores");
    }
    faer::set_global_parallelism(faer::Par::rayon(a.threads));
    let pool = rayon::ThreadPoolBuilder::new().num_threads(a.threads.max(1)).build()?;

    // ---- read the store -------------------------------------------------------------------
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open(&a.input).context("open input zarr")?).context("open AnnData")?;
    let n = ad.n_obs();
    let g = ad.n_vars();
    let names = ad.obs_names().into_vec();
    let obs = ad.read_obs()?;
    let var = ad.read_var()?;
    let total: Vec<f64> = {
        let s = obs.column("total_counts").context("obs column 'total_counts' missing (not an scRNA store?)")?.cast(&polars::prelude::DataType::Float64)?;
        s.f64()?.into_iter().map(|v| v.unwrap_or(f64::NAN)).collect()
    };
    let hvg: Vec<bool> = {
        let s = var.column("highly_variable").context("var column 'highly_variable' missing (not an scRNA store?)")?;
        s.bool()?.into_iter().map(|v| v.unwrap_or(false)).collect()
    };
    let counts = {
        let elem = ad.layers().get("counts").context("layers/counts missing: the store has no raw counts")?;
        let data = elem.lock().as_mut().context("layers/counts missing")?.data().context("read layers/counts")?;
        read_csr(data, "layers/counts")?
    };
    let x = {
        let mut guard = ad.get_x().lock();
        let data = guard.as_mut().context("X missing")?.data().context("read X")?;
        read_csr(data, "X")?
    };
    if counts.nrows() != n || counts.ncols() != g || x.nrows() != n || x.ncols() != g {
        bail!("X / layers/counts shape does not match n_obs x n_vars ({n} x {g})");
    }
    if n < 10 {
        bail!("need at least 10 cells (got {n})");
    }

    // HVG columns of the observed cells (the store's `highly_variable`).
    let hv_idx: Vec<usize> = (0..g).filter(|&j| hvg[j]).collect();
    let h = hv_idx.len();
    if h < 2 || a.n_pcs >= n.min(h) {
        bail!("--n-pcs ({}) must be < min(n_cells, n_hvg) = {}", a.n_pcs, n.min(h));
    }
    let mut hv_col = vec![usize::MAX; g];
    for (c, &j) in hv_idx.iter().enumerate() {
        hv_col[j] = c;
    }

    let target = match a.target_sum {
        Some(t) => t,
        None => infer_target_sum(&x, &counts, &total)?,
    };

    // ---- observed matrix: scaled HVGs, PCA ---------------------------------------------------
    let mut dense = Mat::<f32>::zeros(n, h);
    for i in 0..n {
        let row = x.row(i);
        for (&j, &v) in row.col_indices().iter().zip(row.values()) {
            if hv_col[j] != usize::MAX {
                dense[(i, hv_col[j])] = v;
            }
        }
    }
    let stats = column_mean_sd(&dense);
    scale_columns(&mut dense, a.scale_max as f32);
    let fit = pca_fit(&dense, a.n_pcs);
    drop(dense);
    let k_pc = a.n_pcs;

    // ---- simulate doublets and project ----------------------------------------------------------
    let n_sim = ((a.sim_ratio * n as f64).round() as usize).max(1);
    let pairs = simulate_pairs(n, n_sim, a.seed);
    let z0: Vec<f64> = stats.iter().map(|&(m, s)| scale_value(0.0, m, s, a.scale_max)).collect();
    let mut base = vec![0f64; k_pc];
    for c in 0..h {
        for p in 0..k_pc {
            base[p] += z0[c] * fit.components[[c, p]];
        }
    }
    let sim_scores_pc: Vec<Vec<f64>> = pool.install(|| {
        pairs
            .par_iter()
            .map(|&(ia, ib)| {
                let (ia, ib) = (ia as usize, ib as usize);
                let t = total[ia] + total[ib];
                // merge the two sparse count rows over HVG columns
                let mut acc: Vec<(usize, f32)> = Vec::new();
                for &i in &[ia, ib] {
                    let row = counts.row(i);
                    for (&j, &v) in row.col_indices().iter().zip(row.values()) {
                        if hv_col[j] != usize::MAX {
                            acc.push((hv_col[j], v));
                        }
                    }
                }
                acc.sort_by_key(|e| e.0);
                let mut out = base.clone();
                let mut s = 0;
                while s < acc.len() {
                    let c = acc[s].0;
                    let mut v = 0f32;
                    while s < acc.len() && acc[s].0 == c {
                        v += acc[s].1;
                        s += 1;
                    }
                    let norm = ((v as f64 / t * target).ln_1p()) as f32;
                    let z = scale_value(norm as f64, stats[c].0, stats[c].1, a.scale_max);
                    let dz = z - z0[c];
                    for p in 0..k_pc {
                        out[p] += dz * fit.components[[c, p]];
                    }
                }
                out
            })
            .collect()
    });

    // ---- kNN over observed + simulated ----------------------------------------------------------
    let k = a.n_neighbors.unwrap_or_else(|| default_n_neighbors(n));
    let k_adj = adjusted_k(k, n, n_sim);
    if k < 1 || k_adj >= n + n_sim {
        bail!("--n-neighbors {k} (adjusted {k_adj}) is too large for {n} observed + {n_sim} simulated cells");
    }
    let mut emb = Mat::<f32>::zeros(n + n_sim, k_pc);
    for i in 0..n {
        for p in 0..k_pc {
            emb[(i, p)] = fit.scores[[i, p]] as f32;
        }
    }
    for (s, row) in sim_scores_pc.iter().enumerate() {
        for p in 0..k_pc {
            emb[(n + s, p)] = row[p] as f32;
        }
    }
    let knn = knn_exact(&emb, k_adj, a.threads);
    let (obs_score, sim_score) = knn_scores(&knn, n, a.expected_doublet_rate);

    // ---- threshold ---------------------------------------------------------------------------
    let threshold = match thr_mode {
        Threshold::Fixed(t) => t,
        Threshold::Auto => match threshold_minimum(&sim_score) {
            Ok(t) => t,
            Err(e) => {
                bail!(
                    "--threshold auto failed: {e}\n{}\nRe-run with a numeric --threshold, or check --expected-doublet-rate / --sim-ratio / --n-neighbors",
                    score_summary(&obs_score, &sim_score)
                )
            }
        },
    };
    let predicted: Vec<bool> = obs_score.iter().map(|&s| s > threshold).collect();
    let n_dbl = predicted.iter().filter(|&&p| p).count();
    eprintln!(
        "scDoublet: threshold = {:.4} ({}); {} predicted doublets of {} cells ({:.2}%, expected {:.2}%); k={} (adjusted {}), {} simulated, {} PCs, target_sum={}",
        threshold,
        if matches!(thr_mode, Threshold::Auto) { "auto" } else { "user" },
        n_dbl,
        n,
        100.0 * n_dbl as f64 / n as f64,
        100.0 * a.expected_doublet_rate,
        k,
        k_adj,
        n_sim,
        k_pc,
        target
    );

    // ---- outputs --------------------------------------------------------------------------------
    write_scores_tsv(&sidecar(&a.output, "doublet_scores.tsv"), &names, &obs_score, &predicted)?;
    write_hist_tsv(&sidecar(&a.output, "doublet_hist.tsv"), &obs_score, &sim_score, threshold)?;

    let graphs = ad.obsp().keys();
    if !graphs.is_empty() {
        eprintln!("scDoublet: warning: obsp {:?} not carried to the outputs (graphs over a cell subset are stale); rerun scNeighbors on the kept store", graphs);
    }
    let kept: Vec<usize> = (0..n).filter(|&i| !predicted[i]).collect();
    let removed: Vec<usize> = (0..n).filter(|&i| predicted[i]).collect();
    write_subset(&ad, &kept, &a.output, &obs_score, &predicted)?;
    write_subset(&ad, &removed, &doublets_out, &obs_score, &predicted)?;
    if removed.is_empty() {
        eprintln!("scDoublet: no doublets predicted; {} is a valid store with zero cells", doublets_out.display());
    }
    Ok(())
}

/// Infer `target_sum` from the store: X = log1p(counts / total * target_sum).
fn infer_target_sum(x: &CsrMatrix<f32>, counts: &CsrMatrix<f32>, total: &[f64]) -> Result<f64> {
    let mut est: Vec<f64> = Vec::new();
    'outer: for i in 0..x.nrows() {
        let (xr, cr) = (x.row(i), counts.row(i));
        if xr.nnz() != cr.nnz() {
            bail!("X and layers/counts have different sparsity in row {i}; cannot infer target_sum (pass --target-sum)");
        }
        for (&xv, &cv) in xr.values().iter().zip(cr.values()) {
            if cv > 0.0 && xv > 0.0 {
                est.push((xv as f64).exp_m1() * total[i] / cv as f64);
                if est.len() >= 2000 {
                    break 'outer;
                }
            }
        }
    }
    if est.is_empty() {
        bail!("cannot infer target_sum: no nonzero entries (pass --target-sum)");
    }
    est.sort_by(|a, b| a.total_cmp(b));
    let med = est[est.len() / 2];
    let spread = (est[est.len() - 1] - est[0]) / med;
    if spread > 1e-2 {
        bail!("X is not log1p(counts / total_counts * target_sum) with one target_sum (estimates {:.4e}..{:.4e}); pass --target-sum if the store was normalised differently", est[0], est[est.len() - 1]);
    }
    // scRNA's default 1e4 is stored as f32: snap to it when within float noise.
    let snapped = med.round();
    Ok(if (med - snapped).abs() / snapped.max(1.0) < 1e-3 { snapped } else { med })
}

fn quantiles(v: &[f64]) -> String {
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let q = |p: f64| s[((s.len() - 1) as f64 * p).round() as usize];
    format!("min {:.4} q25 {:.4} median {:.4} q75 {:.4} q90 {:.4} q99 {:.4} max {:.4}", q(0.0), q(0.25), q(0.5), q(0.75), q(0.9), q(0.99), q(1.0))
}

fn score_summary(obs: &[f64], sim: &[f64]) -> String {
    let h = histogram(sim, 20, 0.0, 1.0);
    format!(
        "observed scores: {}\nsimulated scores: {}\nsimulated histogram (20 bins over [0,1]): {:?}",
        quantiles(obs),
        quantiles(sim),
        h
    )
}

fn write_scores_tsv(path: &Path, names: &[String], score: &[f64], pred: &[bool]) -> Result<()> {
    let mut f = std::io::BufWriter::new(std::fs::File::create(path).with_context(|| path.display().to_string())?);
    writeln!(f, "barcode\tdoublet_score\tpredicted_doublet")?;
    for i in 0..names.len() {
        writeln!(f, "{}\t{}\t{}", names[i], score[i], pred[i])?;
    }
    Ok(())
}

/// 50-bin histograms over [0,1] of observed and simulated scores, plus the threshold.
fn write_hist_tsv(path: &Path, obs: &[f64], sim: &[f64], threshold: f64) -> Result<()> {
    const B: usize = 50;
    let (ho, hs) = (histogram(obs, B, 0.0, 1.0), histogram(sim, B, 0.0, 1.0));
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
fn write_subset(ad: &AnnData<Zarr>, idx: &[usize], path: &Path, score: &[f64], pred: &[bool]) -> Result<()> {
    celltools_graph::store::prepare_output(path)?;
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
    celltools_graph::store::drop_consolidated(path)?;
    Ok(())
}
