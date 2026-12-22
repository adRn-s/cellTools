//! cellDoublet-atac-rs: Scrublet-style doublet detection on an ATAC tile/peak AnnData Zarr.
//!
//! Simulates doublets by summing the count rows of random cell pairs, places them in the LSI
//! (TF-IDF + SVD) space fitted on the observed cells, and scores every observed cell by the
//! fraction of simulated neighbours (Scrublet's Bayesian adjustment). Uses only the count matrix:
//! no clustering, labels or other downstream results. Same outputs as cellDoublet-rna-rs.

use anndata::{AnnData, AnnDataOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use celltools_graph::doublet::simulate_pairs;
use celltools_graph::doublet_io::{auto_sim_ratio, neighbor_scores, parse_sim_ratio, SimRatio, parse_neighbors, parse_threshold, read_csr, resolve_threshold, sidecar, write_outputs};
use celltools_graph::lsi::Lsi;
use celltools_graph::npcs::PcsRule;
use celltools_graph::spectral::select_features;
use clap::Parser;
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use celltools_graph::decisions::Decisions;
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use rayon::prelude::*;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(
    name = "cellDoublet-atac",
    about = "Scrublet-style doublet detection on an ATAC tile/peak AnnData Zarr",
    long_about = "Scrublet-style doublet detection on an ATAC cells x tiles (or peaks) AnnData Zarr as \
written by cellCountMatrix-atac (raw counts in X). Doublets are simulated as sums of random cell pairs and scored \
in the LSI space of the observed cells.\n\n\
Writes <output> (kept cells), <output stem>.doublets.zarr (removed cells; always written), \
<output stem>.doublet_scores.tsv (all cells) and <output stem>.doublet_hist.tsv (score histograms). \
Cells below --min-counts are not scored: they stay in <output> with a NaN score."
)]
struct Args {
    #[arg(short, long, help = "input AnnData zarr written by cellCountMatrix-atac")]
    input: PathBuf,
    #[arg(short, long, help = "output zarr with the kept cells; sidecars use its stem (x.zarr -> x.doublets.zarr, x.doublet_scores.tsv)")]
    output: PathBuf,
    /// Simulated doublets per scored cell: a number, or "auto" (the smallest ratio from 1 to 4 whose scores reach
    /// --sim-reliability by split halves of the simulated doublets).
    #[arg(long, default_value = "auto")]
    sim_ratio: String,
    #[arg(long, default_value_t = 0.95, help = "--sim-ratio auto: target split-half reliability (Spearman-Brown) of the observed scores")]
    sim_reliability: f64,
    /// Expected fraction of doublets among the scored cells (Scrublet's expected_doublet_rate).
    #[arg(long, default_value_t = 0.06)]
    expected_doublet_rate: f64,
    /// Neighbours per observed cell before the simulated-ratio adjustment: a number, or "auto" [default: round(0.5*sqrt(n_cells))].
    #[arg(long, default_value = "auto", help = "neighbours per observed cell: a number, or auto (the best of a small grid around the default by observed-vs-simulated separation)")]
    n_neighbors: Option<String>,
    #[arg(long, default_value = "logloss", help = "--n-neighbors auto: how a candidate k is judged: logloss (leave-one-out log-loss of the observed-vs-simulated label), auc (held-out separation of simulated from observed scores), aic or bic (in-sample deviance + penalty on the kNN's N/k effective parameters)")]
    k_criterion: String,
    /// Doublet score cut-off: "auto" (histogram minimum between the two modes of the simulated scores;
    /// the "expected" rule, with a note on stderr, when there is none), "valley" (the minimum only: fails when the
    /// simulated scores are not bimodal), "expected" (flag the top --expected-doublet-rate fraction), "estimate" (flag the top fraction given by a label-free rate estimate, never below --expected-doublet-rate; opt-in heuristic) or a number.
    #[arg(long, default_value = "auto")]
    threshold: String,
    #[arg(long, default_value = "auto-ensemble", help = "LSI components (after dropping the first) for the kNN space: a number, auto-elbow (chord elbow of the scree) or auto-asymptote[:TAU] (first component within TAU, default 0.1, of the scree plateau) or auto-ensemble[:TAU] (the asymptote choice k, scored again at 2k and 4k and averaged); the auto modes fit --max-pcs components")]
    n_pcs: String,
    #[arg(long, default_value_t = 20, help = "components fitted before cutting at the auto choice (auto modes only)")]
    max_pcs: usize,
    #[arg(long, default_value_t = 1000.0, help = "cells with a row sum of X below this are not scored")]
    min_counts: f64,
    #[arg(long, default_value = "auto", help = "features for the LSI: a number, or auto[:F][,max=N] (those detected in at least a fraction F, default 0.005, of the scored cells, between 10000 and 1000000, lowered to N if given)")]
    n_features: String,
    #[arg(long, default_value_t = 0.005, help = "drop this fraction of the least and most accessible features")]
    filter_quantile: f64,
    #[arg(long, env = "CELLTOOLS_SEED", default_value = "0", value_parser = celltools_graph::seed::parse, help = "seed for the doublet pair simulation and the randomised SVD")]
    seed: u64,
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellDoublet-atac: {e:#}");
        std::process::exit(1);
    }
}

fn to_u32(m: &CsrMatrix<f32>) -> Result<CsrMatrix<u32>> {
    let (off, cols, vals) = m.csr_data();
    CsrMatrix::try_from_csr_data(m.nrows(), m.ncols(), off.to_vec(), cols.to_vec(), vals.iter().map(|&v| v.round().max(0.0) as u32).collect())
        .map_err(|e| anyhow::anyhow!("{e:?}"))
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellDoublet-atac", a.verbose.count);
    let sim_spec = parse_sim_ratio(&a.sim_ratio)?;
    if !(a.sim_reliability > 0.0 && a.sim_reliability < 1.0) {
        bail!("--sim-reliability must be in (0, 1) (got {})", a.sim_reliability);
    }
    if !(a.expected_doublet_rate > 0.0 && a.expected_doublet_rate < 1.0) {
        bail!("--expected-doublet-rate must be in (0, 1) (got {})", a.expected_doublet_rate);
    }
    if !(0.0..0.5).contains(&a.filter_quantile) {
        bail!("--filter-quantile must be in [0, 0.5) (got {})", a.filter_quantile);
    }
    let thr_mode = parse_threshold(&a.threshold)?;
    let nb_spec = parse_neighbors(a.n_neighbors.as_deref())?;
    let k_crit = celltools_graph::doublet::parse_k_criterion(&a.k_criterion)?;
    let doublets_out = sidecar(&a.output, "doublets.zarr");
    if [&a.output, &doublets_out].iter().any(|p| p.as_path() == a.input.as_path()) {
        bail!("--input must differ from the output stores");
    }
    faer::set_global_parallelism(faer::Par::rayon(a.threads));
    let pool = rayon::ThreadPoolBuilder::new().num_threads(a.threads.max(1)).build()?;

    if v.enabled(Level::High) {
        v.high(format_args!("input {}: {} bytes", a.input.display(), std::fs::metadata(&a.input)?.len()));
    }
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open(&a.input).context("open input zarr")?).context("open AnnData")?;
    let n = ad.n_obs();
    let names = ad.obs_names().into_vec();
    let x = {
        let mut guard = ad.get_x().lock();
        let data = guard.as_mut().context("X missing")?.data().context("read X")?;
        read_csr(data, "X")?
    };
    v.lap("read store");
    if x.nrows() != n || x.ncols() != ad.n_vars() {
        bail!("X shape does not match n_obs x n_vars");
    }
    let depth: Vec<f64> = (0..n).map(|i| x.row(i).values().iter().map(|&v| v as f64).sum()).collect();
    let fit_rows: Vec<usize> = (0..n).filter(|&i| depth[i] >= a.min_counts && depth[i] > 0.0).collect();
    let nf = fit_rows.len();
    if nf < 50 {
        bail!("only {nf} of {n} cells have X row sum >= --min-counts {} (need at least 50)", a.min_counts);
    }
    let pass: Vec<bool> = (0..n).map(|i| depth[i] >= a.min_counts && depth[i] > 0.0).collect();
    let counts_u32 = to_u32(&x)?;
    let spec = celltools_graph::spectral::parse_n_features(&a.n_features).map_err(|e| anyhow::anyhow!(e))?;
    let choice = celltools_graph::spectral::resolve_n_features_choice(spec, &counts_u32, &pass);
    let n_features = choice.n;
    if let Some(msg) = celltools_graph::spectral::n_features_message("cellDoublet-atac", &a.n_features, spec, &choice, &format!("{nf} scored cells")) {
        eprintln!("{msg}");
    }
    let features = select_features(&counts_u32, &pass, n_features, a.filter_quantile);
    v.lap("select features");
    drop(counts_u32);
    let pcs_rule = celltools_graph::npcs::parse_pcs_rule(&a.n_pcs).map_err(|e| anyhow::anyhow!("--n-pcs: {e}"))?;
    let is_ensemble = matches!(pcs_rule, PcsRule::Ensemble(_));
    let fit_k = match pcs_rule {
        PcsRule::Fixed(k) => k,
        _ => a.max_pcs,
    };
    if fit_k + 1 >= nf.min(features.len()) {
        bail!("--n-pcs / --max-pcs ({fit_k}) must be < min(n_scored_cells, n_features) - 1 = {}", nf.min(features.len()) - 1);
    }

    v.medium(format_args!("{nf} scored cells, {n_features} features, {fit_k} max LSI components"));
    // ---- LSI fitted on the observed cells --------------------------------------------------------
    let lsi = pool.install(|| Lsi::fit(&x, &fit_rows, &features, fit_k, a.seed));
    v.lap("LSI fit");
    let k_pc = match pcs_rule {
        PcsRule::Fixed(k) => k,
        rule => {
            // variance of each component over the fitted cells (scores are X.U): the scree the rules read
            let var: Vec<f64> = (0..fit_k).map(|c| (0..nf).map(|i| lsi.scores[(i, c)].powi(2)).sum::<f64>()).collect();
            let tot: f64 = var.iter().sum();
            let ratio: Vec<f64> = var.iter().map(|v| v / tot).collect();
            let k = match rule {
                PcsRule::Elbow => celltools_graph::npcs::elbow(&ratio),
                PcsRule::Asymptote(t) | PcsRule::Ensemble(t) => celltools_graph::npcs::asymptote(&ratio, t),
                PcsRule::Fixed(k) => k,
            };
            let k = celltools_graph::npcs::with_floor(k, fit_k);
            eprintln!("cellDoublet-atac: --n-pcs {}: using {k} of {fit_k} fitted LSI components (at least {})", a.n_pcs, celltools_graph::npcs::MIN_SCREE_PCS);
            k
        }
    };

    // ---- simulate doublets and project ----------------------------------------------------------
    let project = |pairs: &[(u32, u32)]| -> Vec<Vec<f64>> {
        pool.install(|| {
            pairs
                .par_iter()
                .map(|&(ia, ib)| {
                    let mut e: Vec<(usize, f32)> = Vec::new();
                    for &i in &[fit_rows[ia as usize], fit_rows[ib as usize]] {
                        let row = x.row(i);
                        e.extend(row.col_indices().iter().copied().zip(row.values().iter().copied()));
                    }
                    lsi.project(&e)
                })
                .collect()
        })
    };
    let build = |sim_pc: &[Vec<f64>], kk: usize| -> Mat<f32> {
        let mut emb = Mat::<f32>::zeros(nf + sim_pc.len(), kk);
        for i in 0..nf {
            for p in 0..kk {
                emb[(i, p)] = lsi.scores[(i, p)] as f32;
            }
        }
        for (s, row) in sim_pc.iter().enumerate() {
            for p in 0..kk {
                emb[(nf + s, p)] = row[p] as f32;
            }
        }
        emb
    };
    let mut n_sim = match sim_spec {
        SimRatio::Fixed(r) => ((r * nf as f64).round() as usize).max(1),
        SimRatio::Auto => nf.max(4),
    };
    let mut sim_pc = project(&simulate_pairs(nf, n_sim, a.seed));
    let mut emb = build(&sim_pc, k_pc);
    v.lap("simulate and project");
    if sim_spec == SimRatio::Auto {
        let (r, rel) = auto_sim_ratio(&emb, nf, a.expected_doublet_rate, a.sim_reliability, a.threads);
        let want = (r * nf as f64).round() as usize;
        eprintln!("cellDoublet-atac: --sim-ratio auto: split-half Spearman {rel:.4} at ratio 0.5 each; ratio {r} reaches reliability {}", a.sim_reliability);
        if want > n_sim {
            // pair streams are prefixes of each other, so only the new pairs are projected
            sim_pc.extend(project(&simulate_pairs(nf, want, a.seed)[n_sim..]));
            n_sim = want;
            emb = build(&sim_pc, k_pc);
        }
    }

    // ---- kNN over observed + simulated ----------------------------------------------------------
    let pc_sets = if is_ensemble { celltools_graph::npcs::ensemble_sizes(k_pc, fit_k) } else { vec![k_pc] };
    let (k, k_adj, mut fit_score, mut sim_score) = neighbor_scores(&emb, nf, a.expected_doublet_rate, &nb_spec, k_crit, a.threads, "cellDoublet-atac")?;
    v.lap("kNN scores");
    if pc_sets.len() > 1 {
        // the scree choice is scored again in larger spaces and the Bayesian scores are averaged
        eprintln!("cellDoublet-atac: --n-pcs auto-ensemble: averaging the scores at {pc_sets:?} components");
        for &kk in &pc_sets[1..] {
            let e = build(&sim_pc, kk);
            let (_, _, f, s) = neighbor_scores(&e, nf, a.expected_doublet_rate, &nb_spec, k_crit, a.threads, "cellDoublet-atac")?;
            fit_score.iter_mut().zip(&f).for_each(|(x, y)| *x += y);
            sim_score.iter_mut().zip(&s).for_each(|(x, y)| *x += y);
        }
        let m = pc_sets.len() as f64;
        fit_score.iter_mut().for_each(|x| *x /= m);
        sim_score.iter_mut().for_each(|x| *x /= m);
    }
    let mut score = vec![f64::NAN; n];
    for (pos, &i) in fit_rows.iter().enumerate() {
        score[i] = fit_score[pos];
    }

    // ---- threshold and outputs --------------------------------------------------------------------
    let (threshold, rule) = resolve_threshold(&thr_mode, &fit_score, &sim_score, a.expected_doublet_rate, "cellDoublet-atac")?;
    let n_dbl = fit_score.iter().filter(|&&s| s > threshold).count();
    v.medium(format_args!("threshold {threshold:.4} ({rule}), k={k} (adjusted {k_adj}), {n_sim} simulated, {k_pc} LSI components"));
    v.medium(format_args!("seed = {}", a.seed));
    eprintln!(
        "cellDoublet-atac: threshold = {:.4} ({}); {} predicted doublets of {} scored cells ({:.2}%, expected {:.2}%); {} cells below --min-counts not scored; k={} (adjusted {}), {} simulated, {} LSI components, {} features",
        threshold,
        rule,
        n_dbl,
        nf,
        100.0 * n_dbl as f64 / nf as f64,
        100.0 * a.expected_doublet_rate,
        n - nf,
        k,
        k_adj,
        n_sim,
        k_pc,
        features.len()
    );
    v.lap("threshold");
    let mut dec = Decisions::new("cellDoublet-atac", "doublets");
    dec.diagnostic("seed", a.seed);
    if matches!(thr_mode, celltools_graph::doublet_io::Threshold::Auto) {
        dec.resolve("threshold", threshold, &rule);
    }
    if sim_spec == SimRatio::Auto {
        dec.resolve("sim_ratio", n_sim as f64 / nf as f64, &format!("smallest ratio from 1 to 4 (steps of 0.5) whose split-half reliability reaches {}", a.sim_reliability));
    }
    if matches!(nb_spec, celltools_graph::doublet_io::Neighbors::Auto) {
        dec.resolve("n_neighbors", k, &format!("best of a grid around round(0.5 sqrt(n_cells)) by --k-criterion {}", a.k_criterion));
    }
    dec.count("cells_in", nf);
    dec.count("flagged", n_dbl);
    dec.diagnostic("n_pcs", k_pc);
    dec.diagnostic("n_neighbors_adjusted", k_adj);
    dec.write(&a.output)?;
    write_outputs(&ad, &a.output, &names, &score, &sim_score, threshold, "cellDoublet-atac")
}
