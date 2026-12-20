//! cellDoublet-rna-rs: Scrublet-style doublet detection on an cellRNA-rs AnnData Zarr.
//!
//! Simulates doublets by summing raw counts of random cell pairs (`--sim-mode cross-cluster`: pairs of different clusters), normalises them like the store
//! (log1p(counts / total * target_sum)), scales with the observed cells' HVG statistics, projects
//! them into a PCA fitted on the observed cells, and scores every observed cell by the fraction of
//! simulated neighbours (Scrublet's Bayesian adjustment). Cells above the threshold are written to
//! `<output>.doublets.zarr`, the rest to `<output>`.

use anndata::{AnnData, AnnDataOp, AxisArraysOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use celltools_graph::cluster::{leiden, LeidenParams, Quality};
use celltools_graph::doublet::{default_n_neighbors, simulate_pairs, simulate_pairs_cross};
use celltools_graph::graph::{knn_exact, knn_graph_unweighted};
use celltools_graph::doublet_io::{auto_sim_ratio, neighbor_scores, parse_sim_ratio, SimRatio, parse_neighbors, parse_threshold, read_csr, resolve_threshold, sidecar, write_outputs};
use celltools_graph::hvg;
use celltools_graph::rna_core::{column_mean_sd, pca_fit, scale_columns, scale_value};
use clap::Parser;
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use rayon::prelude::*;
use celltools_graph::decisions::Decisions;
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use std::collections::HashSet;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(
    name = "cellDoublet-rna",
    about = "Scrublet-style doublet detection on an cellRNA AnnData Zarr",
    long_about = "Scrublet-style doublet detection on an cellRNA AnnData Zarr (needs layers/counts, \
var/highly_variable and X = log1p(counts / total * target_sum), as written by cellRNA).\n\n\
Writes <output> (kept cells), <output stem>.doublets.zarr (removed cells; always written), \
<output stem>.doublet_scores.tsv (all cells) and <output stem>.doublet_hist.tsv (score histograms)."
)]
struct Args {
    #[arg(short, long, help = "input AnnData zarr written by cellRNA")]
    input: PathBuf,
    #[arg(short, long, help = "output zarr with the kept cells; sidecars use its stem (x.zarr -> x.doublets.zarr, x.doublet_scores.tsv)")]
    output: PathBuf,
    /// Simulated doublets per observed cell: a number, or "auto" (the smallest ratio from 1 to 4 whose scores reach
    /// --sim-reliability by split halves of the simulated doublets).
    #[arg(long, default_value = "auto")]
    sim_ratio: String,
    #[arg(long, default_value_t = 0.95, help = "--sim-ratio auto: target split-half reliability (Spearman-Brown) of the observed scores")]
    sim_reliability: f64,
    /// Expected fraction of doublets among the observed cells (Scrublet's expected_doublet_rate).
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
    #[arg(long, default_value = "auto-ensemble", help = "principal components for the kNN space: a number, auto-elbow (elbow of the singular values of a --max-pcs fit), auto-asymptote[:TAU] (first PC within TAU, default 0.1, of the scree plateau), auto-ensemble[:TAU] (the asymptote choice k, scored again at 2k and 4k and averaged) or auto-jackstraw (leading PCs with JackStraw KS p < --jackstraw-alpha); the auto modes write <output stem>.pca_stats.tsv")]
    n_pcs: String,
    #[arg(long, default_value_t = 50, help = "PCs fitted before cutting at the auto choice (auto modes only; clamped to min(n_cells, n_hvg) - 1)")]
    max_pcs: usize,
    #[arg(long, default_value_t = 100, help = "JackStraw permutation replicates (--n-pcs auto-jackstraw)")]
    jackstraw_replicates: usize,
    #[arg(long, default_value_t = 0.05, help = "JackStraw: fraction of HVGs permuted per replicate")]
    jackstraw_prop: f64,
    #[arg(long, default_value_t = 0.05, help = "JackStraw: per-PC significance cut-off")]
    jackstraw_alpha: f64,
    #[arg(long, help = "normalisation target sum of the store [default: inferred from X and layers/counts]")]
    target_sum: Option<f64>,
    #[arg(long, default_value_t = 10.0)]
    scale_max: f64,
    #[arg(long, env = "CELLTOOLS_SEED", default_value = "0", value_parser = celltools_graph::seed::parse, help = "seed for the doublet pair simulation and the --sim-mode cross-cluster Leiden clustering")]
    seed: u64,
    #[arg(long, default_value = "random", help = "simulated doublet pairs: random (any two observed cells) or cross-cluster (two cells of different clusters; Leiden on the observed kNN graph in the kNN PC space, resolution 1)")]
    sim_mode: String,
    #[arg(long, default_value = "knn", help = "cell score: knn (Bayes-adjusted simulated-neighbour fraction) or classifier (gradient-boosted trees separating simulated from observed cells on neighbour fractions at several k, library size and the first PCs; out-of-fold 3-fold scores)")]
    score: String,
    #[arg(long, help = "--score classifier: leave the library-size feature out (diagnostic; opt-in)")]
    classifier_no_lib: bool,
    #[arg(long, default_value_t = 0, help = "--score classifier: refit N times without the top expected-rate fraction of observed cells as training examples of real cells (scDblFinder-style refinement; opt-in)")]
    classifier_iter: usize,
    /// Re-select this many HVGs from layers/counts instead of using the store's var/highly_variable
    /// (setting this or any --hvg-* flag; default method loess_variance, 2000 genes).
    #[arg(long)]
    n_hvg: Option<usize>,
    #[command(flatten)]
    hvg: hvg::HvgArgs,
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellDoublet-rna: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellDoublet-rna", a.verbose.count);
    let sim_spec = parse_sim_ratio(&a.sim_ratio)?;
    if !(a.sim_reliability > 0.0 && a.sim_reliability < 1.0) {
        bail!("--sim-reliability must be in (0, 1) (got {})", a.sim_reliability);
    }
    if !(a.expected_doublet_rate > 0.0 && a.expected_doublet_rate < 1.0) {
        bail!("--expected-doublet-rate must be in (0, 1) (got {})", a.expected_doublet_rate);
    }
    let mut thr_mode = parse_threshold(&a.threshold)?;
    let nb_spec = parse_neighbors(a.n_neighbors.as_deref())?;
    let k_crit = celltools_graph::doublet::parse_k_criterion(&a.k_criterion)?;
    let cross_cluster = match a.sim_mode.as_str() {
        "random" => false,
        "cross-cluster" => true,
        s => bail!("--sim-mode must be random or cross-cluster (got {s})"),
    };
    let use_classifier = match a.score.as_str() {
        "knn" => false,
        "classifier" => true,
        s => bail!("--score must be knn or classifier (got {s})"),
    };
    if (a.classifier_no_lib || a.classifier_iter > 0) && !use_classifier {
        bail!("--classifier-no-lib and --classifier-iter need --score classifier");
    }
    // The valley rule is built for the kNN scores. Classifier scores are probabilities, and their histogram has a low
    // valley on some seeds (Kang B 480 calls, stim 3182 of 14345) and none on others, so auto uses the expected rate.
    if use_classifier && matches!(thr_mode, celltools_graph::doublet_io::Threshold::Auto) {
        eprintln!("cellDoublet-rna: NOTE --score classifier with --threshold auto: using the expected-doublet-rate rule (the histogram valley is unstable on classifier probabilities)");
        thr_mode = celltools_graph::doublet_io::Threshold::Expected;
    }
    let doublets_out = sidecar(&a.output, "doublets.zarr");
    if [&a.output, &doublets_out].iter().any(|p| p.as_path() == a.input.as_path()) {
        bail!("--input must differ from the output stores");
    }
    faer::set_global_parallelism(faer::Par::rayon(a.threads));
    let pool = rayon::ThreadPoolBuilder::new().num_threads(a.threads.max(1)).build()?;

    if v.enabled(Level::High) {
        v.high(format_args!("input {}: {} bytes", a.input.display(), std::fs::metadata(&a.input)?.len()));
    }
    // ---- read the store -------------------------------------------------------------------
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open(&a.input).context("open input zarr")?).context("open AnnData")?;
    let n = ad.n_obs();
    let g = ad.n_vars();
    let names = ad.obs_names().into_vec();
    let obs = ad.read_obs()?;
    let var = ad.read_var()?;
    let total: Vec<f64> = {
        let s = obs.column("total_counts").context("obs column 'total_counts' missing (not an cellRNA store?)")?.cast(&polars::prelude::DataType::Float64)?;
        s.f64()?.into_iter().map(|v| v.unwrap_or(f64::NAN)).collect()
    };
    let mut hvg: Vec<bool> = {
        let s = var.column("highly_variable").context("var column 'highly_variable' missing (not an cellRNA store?)")?;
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
    v.lap("read store");
    if counts.nrows() != n || counts.ncols() != g || x.nrows() != n || x.ncols() != g {
        bail!("X / layers/counts shape does not match n_obs x n_vars ({n} x {g})");
    }
    if n < 10 {
        bail!("need at least 10 cells (got {n})");
    }

    let target = match a.target_sum {
        Some(t) => t,
        None => infer_target_sum(&x, &counts, &total)?,
    };

    // Optional re-selection of the HVGs from layers/counts (same methods as cellRNA).
    let hvg_spec = a.hvg.resolve()?;
    if hvg_spec.explicit || a.n_hvg.is_some() {
        let rows: Vec<Vec<(usize, f32)>> = (0..n)
            .map(|i| {
                let r = counts.row(i);
                r.col_indices().iter().copied().zip(r.values().iter().copied()).collect()
            })
            .collect();
        let sel = hvg::select(&hvg_spec.spec, &rows, &total, target, g, a.n_hvg.unwrap_or(2000), a.threads)?;
        hvg = sel.rank.iter().map(|r| r.is_some()).collect();
        eprintln!("cellDoublet-rna: re-selected {} HVGs with {} (store column ignored)", hvg.iter().filter(|&&b| b).count(), hvg_spec.spec.method_name());
    }
    v.lap("HVG selection");

    // HVG columns of the observed cells (the store's `highly_variable` unless re-selected).
    let hv_idx: Vec<usize> = (0..g).filter(|&j| hvg[j]).collect();
    let h = hv_idx.len();
    v.medium(format_args!("{n} cells, {g} genes, {h} HVGs, target_sum {target}"));
    v.medium(format_args!("seed = {}", a.seed));
    // `auto-asymptote[:TAU]` is the elbow path with the plateau rule
    let (asymptote, is_ensemble) = match celltools_graph::npcs::parse_pcs_rule(&a.n_pcs) {
        Ok(celltools_graph::npcs::PcsRule::Asymptote(t)) => (Some(t), false),
        Ok(celltools_graph::npcs::PcsRule::Ensemble(t)) => (Some(t), true),
        _ => (None, false),
    };
    let spec = if asymptote.is_some() {
        celltools_graph::npcs::DimsSpec::AutoElbow
    } else {
        celltools_graph::npcs::parse_dims(&a.n_pcs).map_err(|e| anyhow::anyhow!("--n-pcs: {e}"))?
    };
    let auto_pcs = !matches!(spec, celltools_graph::npcs::DimsSpec::Fixed(_));
    let fit_k = match spec {
        celltools_graph::npcs::DimsSpec::Fixed(k) => k,
        _ => a.max_pcs.min(n.min(h).saturating_sub(1)),
    };
    if h < 2 || fit_k == 0 || fit_k >= n.min(h) {
        bail!("--n-pcs ({fit_k}) must be in 1..min(n_cells, n_hvg) = {}", n.min(h));
    }
    let mut hv_col = vec![usize::MAX; g];
    for (c, &j) in hv_idx.iter().enumerate() {
        hv_col[j] = c;
    }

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
    let fit = pca_fit(&dense, fit_k);
    let k_pc = match spec {
        celltools_graph::npcs::DimsSpec::Fixed(k) => k,
        auto => {
            use celltools_graph::npcs;
            let (e, js) = if auto == npcs::DimsSpec::AutoElbow {
                (Some(match asymptote { Some(t) => npcs::with_floor(npcs::asymptote(&fit.ratio, t), fit_k), None => npcs::elbow(&fit.ratio) }), None)
            } else {
                (None, Some(npcs::jackstraw(&dense, fit_k, a.jackstraw_replicates, a.jackstraw_prop, a.seed)?))
            };
            let n_js = js.as_ref().map(|j| npcs::selected_prefix(&j.p, a.jackstraw_alpha));
            let k = e.or(n_js).unwrap_or(0);
            npcs::write_stats_tsv(&sidecar(&a.output, "pca_stats.tsv"), &fit.ratio, e, js.as_ref(), n_js)?;
            eprintln!("cellDoublet: --n-pcs {}: using {k} of {fit_k} fitted PCs", a.n_pcs);
            if k == 0 {
                bail!("--n-pcs {}: no PC is significant; give a number instead", a.n_pcs);
            }
            k
        }
    };
    drop(dense);
    // an ensemble scores the scree choice again in 2x and 4x spaces: simulated cells are projected once, at the widest
    let pc_sets = if is_ensemble { celltools_graph::npcs::ensemble_sizes(k_pc, fit_k) } else { vec![k_pc] };
    let k_max = *pc_sets.last().unwrap_or(&k_pc);

    // ---- simulate doublets and project ----------------------------------------------------------
    let z0: Vec<f64> = stats.iter().map(|&(m, s)| scale_value(0.0, m, s, a.scale_max)).collect();
    let mut base = vec![0f64; k_max];
    for c in 0..h {
        for p in 0..k_max {
            base[p] += z0[c] * fit.components[[c, p]];
        }
    }
    let project = |pairs: &[(u32, u32)]| -> Vec<Vec<f64>> {
      pool.install(|| {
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
                    for p in 0..k_max {
                        out[p] += dz * fit.components[[c, p]];
                    }
                }
                out
            })
            .collect()
      })
    };
    let build = |sim_pc: &[Vec<f64>], kk: usize| -> Mat<f32> {
        let mut emb = Mat::<f32>::zeros(n + sim_pc.len(), kk);
        for i in 0..n {
            for p in 0..kk {
                emb[(i, p)] = fit.scores[[i, p]] as f32;
            }
        }
        for (s, row) in sim_pc.iter().enumerate() {
            for p in 0..kk {
                emb[(n + s, p)] = row[p] as f32;
            }
        }
        emb
    };
    // ---- cross-cluster simulation: clusters of the observed cells (Leiden on their kNN graph, same PCs as the scores)
    let clusters: Option<Vec<u32>> = if cross_cluster {
        let kc = default_n_neighbors(n);
        let obs = build(&[], k_pc);
        let knn = knn_exact(&obs, kc, a.threads);
        let params = LeidenParams { resolution: 1.0, quality: Quality::Modularity, seed: a.seed, restarts: 1, min_cluster_size: 0 };
        let labels = leiden(&knn_graph_unweighted(&knn), &params);
        let n_clusters = labels.iter().collect::<HashSet<_>>().len();
        eprintln!("cellDoublet-rna: --sim-mode cross-cluster: {n_clusters} Leiden clusters of the observed cells (kNN k={kc})");
        Some(labels)
    } else {
        None
    };
    let sim_pairs = |m: usize| -> Result<Vec<(u32, u32)>> {
        match &clusters {
            Some(l) => simulate_pairs_cross(l, m, a.seed),
            None => Ok(simulate_pairs(n, m, a.seed)),
        }
    };
    let mut n_sim = match sim_spec {
        SimRatio::Fixed(r) => ((r * n as f64).round() as usize).max(1),
        SimRatio::Auto => n.max(4),
    };
    let mut sim_pc = project(&sim_pairs(n_sim)?);
    let mut emb = build(&sim_pc, k_pc);
    v.lap("simulate and project");
    if sim_spec == SimRatio::Auto {
        let (r, rel) = auto_sim_ratio(&emb, n, a.expected_doublet_rate, a.sim_reliability, a.threads);
        let want = (r * n as f64).round() as usize;
        eprintln!("cellDoublet-rna: --sim-ratio auto: split-half Spearman {rel:.4} at ratio 0.5 each; ratio {r} reaches reliability {}", a.sim_reliability);
        if want > n_sim {
            // pair streams are prefixes of each other, so only the new pairs are projected
            sim_pc.extend(project(&sim_pairs(want)?[n_sim..]));
            n_sim = want;
            emb = build(&sim_pc, k_pc);
        }
    }

    // ---- kNN over observed + simulated ----------------------------------------------------------
    let (k, k_adj, mut obs_score, mut sim_score) = neighbor_scores(&emb, n, a.expected_doublet_rate, &nb_spec, k_crit, a.threads, "cellDoublet-rna")?;
    v.lap("kNN scores");
    if pc_sets.len() > 1 {
        eprintln!("cellDoublet-rna: --n-pcs auto-ensemble: averaging the scores at {pc_sets:?} components");
        for &kk in &pc_sets[1..] {
            let e = build(&sim_pc, kk);
            let (_, _, f, s) = neighbor_scores(&e, n, a.expected_doublet_rate, &nb_spec, k_crit, a.threads, "cellDoublet-rna")?;
            obs_score.iter_mut().zip(&f).for_each(|(x, y)| *x += y);
            sim_score.iter_mut().zip(&s).for_each(|(x, y)| *x += y);
        }
        let m = pc_sets.len() as f64;
        obs_score.iter_mut().for_each(|x| *x /= m);
        sim_score.iter_mut().for_each(|x| *x /= m);
    }

    // ---- classifier score: simulated vs observed on neighbour fractions, library size and leading PCs -------------
    if use_classifier {
        let rows = n + n_sim;
        let ks = [5usize, 10, 20, 40];
        let kmax = ks[ks.len() - 1].min(rows - 1);
        let knn = knn_exact(&emb, kmax, a.threads);
        let pairs = sim_pairs(n_sim)?;
        let n_pc = k_pc.min(5);
        let lib: Vec<f64> = (0..rows).map(|r| if r < n { total[r] } else { total[pairs[r - n].0 as usize] + total[pairs[r - n].1 as usize] }).collect();
        let (x, d) = celltools_graph::doublet_io::classifier_features(&knn, n, &ks, &lib, &emb, n_pc, !a.classifier_no_lib);
        let y: Vec<bool> = (0..rows).map(|r| r >= n).collect();
        let params = celltools_graph::gbm::Params { seed: a.seed, ..Default::default() };
        let mut exclude = vec![false; rows];
        let mut prob = celltools_graph::gbm::out_of_fold(&x, d, &y, &exclude, &params, a.threads);
        // scDblFinder-style refinement: the top expected-rate fraction of observed cells are putative doublets, so
        // they leave the training set (still scored) and the model is refit without them as "real" examples
        let n_put = ((a.expected_doublet_rate * n as f64).ceil() as usize).min(n);
        for _ in 0..a.classifier_iter {
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by(|&i, &j| prob[j].total_cmp(&prob[i]));
            exclude[..n].fill(false);
            for &i in &order[..n_put] {
                exclude[i] = true;
            }
            prob = celltools_graph::gbm::out_of_fold(&x, d, &y, &exclude, &params, a.threads);
        }
        obs_score = prob[..n].to_vec();
        sim_score = prob[n..].to_vec();
        eprintln!("cellDoublet-rna: --score classifier: {d} features, 3-fold out-of-fold scores, {} refit(s) without the top {n_put} observed cells", a.classifier_iter);
        v.lap("classifier scores");
    }

    // ---- threshold ---------------------------------------------------------------------------
    let (threshold, rule) = resolve_threshold(&thr_mode, &obs_score, &sim_score, a.expected_doublet_rate, "cellDoublet-rna")?;
    let n_dbl = obs_score.iter().filter(|&&s| s > threshold).count();
    v.medium(format_args!("threshold {threshold:.4} ({rule}), k={k} (adjusted {k_adj}), {n_sim} simulated, {k_pc} PCs"));
    eprintln!(
        "cellDoublet-rna: threshold = {:.4} ({}); {} predicted doublets of {} cells ({:.2}%, expected {:.2}%); k={} (adjusted {}), {} simulated, {} PCs, target_sum={}",
        threshold,
        rule,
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
    write_outputs(&ad, &a.output, &names, &obs_score, &sim_score, threshold, "cellDoublet-rna")?;
    v.lap("write outputs");

    let mut dec = Decisions::new("cellDoublet-rna", "doublets");
    dec.diagnostic("seed", a.seed);
    if matches!(thr_mode, celltools_graph::doublet_io::Threshold::Auto) {
        dec.resolve("threshold", threshold, &format!("--threshold auto: {}", if rule.contains("fallback") { "no valley in the simulated scores; flag the top expected-doublet-rate fraction of observed scores" } else { "histogram minimum between the two modes of the simulated scores" }));
    }
    if sim_spec == SimRatio::Auto {
        dec.resolve("sim_ratio", n_sim as f64 / n as f64, &format!("smallest ratio from 1 to 4 (steps of 0.5) whose split-half reliability reaches {}", a.sim_reliability));
    }
    if matches!(nb_spec, celltools_graph::doublet_io::Neighbors::Auto) {
        dec.resolve("n_neighbors", k, &format!("best of a grid around round(0.5 sqrt(n_cells)) by --k-criterion {}", a.k_criterion));
    }
    if auto_pcs {
        dec.resolve("n_pcs", k_pc, &format!("--n-pcs {}: scree choice on a {fit_k}-PC fit", a.n_pcs));
    }
    dec.count("cells_in", n);
    dec.count("flagged", n_dbl);
    let rule_name = if rule.contains("fallback") { "expected-rate fallback" } else if rule.ends_with("valley") { "valley" } else { rule };
    dec.diagnostic("threshold_rule", rule_name);
    dec.diagnostic("threshold", threshold);
    dec.diagnostic("expected_rate", a.expected_doublet_rate);
    dec.diagnostic("n_pcs", k_pc);
    dec.diagnostic("n_neighbors", k);
    dec.diagnostic("n_neighbors_adjusted", k_adj);
    dec.diagnostic("n_simulated", n_sim);
    dec.diagnostic("scores_tsv", sidecar(&a.output, "doublet_scores.tsv").display().to_string());
    dec.diagnostic("hist_tsv", sidecar(&a.output, "doublet_hist.tsv").display().to_string());
    dec.diagnostic("doublets_store", doublets_out.display().to_string());
    if auto_pcs {
        dec.diagnostic("pca_stats_tsv", sidecar(&a.output, "pca_stats.tsv").display().to_string());
    }
    if rule.contains("fallback") {
        dec.warn(format!("no valley in the simulated doublet scores: flagged the top {:.2}% of observed scores (the expected doublet rate) instead", 100.0 * a.expected_doublet_rate));
    }
    dec.write(&a.output)?;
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
    // cellRNA's default 1e4 is stored as f32: snap to it when within float noise.
    let snapped = med.round();
    Ok(if (med - snapped).abs() / snapped.max(1.0) < 1e-3 { snapped } else { med })
}

