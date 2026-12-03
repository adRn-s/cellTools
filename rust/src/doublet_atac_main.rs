//! scDoublet-atac-rs: Scrublet-style doublet detection on an ATAC tile/peak AnnData Zarr.
//!
//! Simulates doublets by summing the count rows of random cell pairs, places them in the LSI
//! (TF-IDF + SVD) space fitted on the observed cells, and scores every observed cell by the
//! fraction of simulated neighbours (Scrublet's Bayesian adjustment). Uses only the count matrix:
//! no clustering, labels or other downstream results. Same outputs as scDoublet-rna-rs.

use anndata::{AnnData, AnnDataOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use celltools_graph::doublet::{adjusted_k, default_n_neighbors, knn_scores, simulate_pairs};
use celltools_graph::doublet_io::{parse_threshold, read_csr, resolve_threshold, sidecar, write_outputs, Threshold};
use celltools_graph::graph::knn_exact;
use celltools_graph::lsi::Lsi;
use celltools_graph::spectral::select_features;
use clap::Parser;
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use rayon::prelude::*;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(
    name = "scDoublet-atac",
    about = "Scrublet-style doublet detection on an ATAC tile/peak AnnData Zarr",
    long_about = "Scrublet-style doublet detection on an ATAC cells x tiles (or peaks) AnnData Zarr as \
written by scCountMatrix (raw counts in X). Doublets are simulated as sums of random cell pairs and scored \
in the LSI space of the observed cells.\n\n\
Writes <output> (kept cells), <output stem>.doublets.zarr (removed cells; always written), \
<output stem>.doublet_scores.tsv (all cells) and <output stem>.doublet_hist.tsv (score histograms). \
Cells below --min-counts are not scored: they stay in <output> with a NaN score."
)]
struct Args {
    #[arg(short, long, help = "input AnnData zarr written by scCountMatrix")]
    input: PathBuf,
    #[arg(short, long, help = "output zarr with the kept cells; sidecars use its stem (x.zarr -> x.doublets.zarr, x.doublet_scores.tsv)")]
    output: PathBuf,
    /// Simulated doublets per scored cell.
    #[arg(long, default_value_t = 2.0)]
    sim_ratio: f64,
    /// Expected fraction of doublets among the scored cells (Scrublet's expected_doublet_rate).
    #[arg(long, default_value_t = 0.06)]
    expected_doublet_rate: f64,
    /// Neighbours per observed cell before the simulated-ratio adjustment [default: round(0.5*sqrt(n_cells))].
    #[arg(long)]
    n_neighbors: Option<usize>,
    /// Doublet score cut-off: "auto" (histogram minimum between the two modes of the simulated scores;
    /// fails if they are not bimodal), "expected" (flag the top --expected-doublet-rate fraction) or a number.
    #[arg(long, default_value = "auto")]
    threshold: String,
    #[arg(long, default_value_t = 30, help = "LSI components (after dropping the first) for the kNN space")]
    n_pcs: usize,
    #[arg(long, default_value_t = 1000.0, help = "cells with a row sum of X below this are not scored")]
    min_counts: f64,
    #[arg(long, default_value_t = 50_000)]
    n_features: usize,
    #[arg(long, default_value_t = 0.005, help = "drop this fraction of the least and most accessible features")]
    filter_quantile: f64,
    #[arg(long, default_value_t = 0, help = "seed for the doublet pair simulation and the randomised SVD")]
    seed: u64,
    #[arg(short = 'p', long, default_value_t = 4)]
    threads: usize,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scDoublet-atac: {e:#}");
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
    if !(a.sim_ratio > 0.0 && a.sim_ratio.is_finite()) {
        bail!("--sim-ratio must be > 0 (got {})", a.sim_ratio);
    }
    if !(a.expected_doublet_rate > 0.0 && a.expected_doublet_rate < 1.0) {
        bail!("--expected-doublet-rate must be in (0, 1) (got {})", a.expected_doublet_rate);
    }
    if !(0.0..0.5).contains(&a.filter_quantile) {
        bail!("--filter-quantile must be in [0, 0.5) (got {})", a.filter_quantile);
    }
    let thr_mode = parse_threshold(&a.threshold)?;
    let doublets_out = sidecar(&a.output, "doublets.zarr");
    if [&a.output, &doublets_out].iter().any(|p| p.as_path() == a.input.as_path()) {
        bail!("--input must differ from the output stores");
    }
    faer::set_global_parallelism(faer::Par::rayon(a.threads));
    let pool = rayon::ThreadPoolBuilder::new().num_threads(a.threads.max(1)).build()?;

    let ad: AnnData<Zarr> = AnnData::open(Zarr::open(&a.input).context("open input zarr")?).context("open AnnData")?;
    let n = ad.n_obs();
    let names = ad.obs_names().into_vec();
    let x = {
        let mut guard = ad.get_x().lock();
        let data = guard.as_mut().context("X missing")?.data().context("read X")?;
        read_csr(data, "X")?
    };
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
    let features = select_features(&to_u32(&x)?, &pass, a.n_features, a.filter_quantile);
    if a.n_pcs + 1 >= nf.min(features.len()) {
        bail!("--n-pcs ({}) must be < min(n_scored_cells, n_features) - 1 = {}", a.n_pcs, nf.min(features.len()) - 1);
    }

    // ---- LSI fitted on the observed cells --------------------------------------------------------
    let lsi = pool.install(|| Lsi::fit(&x, &fit_rows, &features, a.n_pcs, a.seed));
    let k_pc = a.n_pcs;

    // ---- simulate doublets and project ----------------------------------------------------------
    let n_sim = ((a.sim_ratio * nf as f64).round() as usize).max(1);
    let pairs = simulate_pairs(nf, n_sim, a.seed);
    let sim_pc: Vec<Vec<f64>> = pool.install(|| {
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
    });

    // ---- kNN over observed + simulated ----------------------------------------------------------
    let k = a.n_neighbors.unwrap_or_else(|| default_n_neighbors(nf));
    let k_adj = adjusted_k(k, nf, n_sim);
    if k < 1 || k_adj >= nf + n_sim {
        bail!("--n-neighbors {k} (adjusted {k_adj}) is too large for {nf} observed + {n_sim} simulated cells");
    }
    let mut emb = Mat::<f32>::zeros(nf + n_sim, k_pc);
    for i in 0..nf {
        for p in 0..k_pc {
            emb[(i, p)] = lsi.scores[(i, p)] as f32;
        }
    }
    for (s, row) in sim_pc.iter().enumerate() {
        for p in 0..k_pc {
            emb[(nf + s, p)] = row[p] as f32;
        }
    }
    let knn = knn_exact(&emb, k_adj, a.threads);
    let (fit_score, sim_score) = knn_scores(&knn, nf, a.expected_doublet_rate);
    let mut score = vec![f64::NAN; n];
    for (pos, &i) in fit_rows.iter().enumerate() {
        score[i] = fit_score[pos];
    }

    // ---- threshold and outputs --------------------------------------------------------------------
    let threshold = resolve_threshold(&thr_mode, &fit_score, &sim_score, a.expected_doublet_rate)?;
    let n_dbl = fit_score.iter().filter(|&&s| s > threshold).count();
    eprintln!(
        "scDoublet-atac: threshold = {:.4} ({}); {} predicted doublets of {} scored cells ({:.2}%, expected {:.2}%); {} cells below --min-counts not scored; k={} (adjusted {}), {} simulated, {} LSI components, {} features",
        threshold,
        match thr_mode { Threshold::Auto => "auto", Threshold::Expected => "expected rate", Threshold::Fixed(_) => "user" },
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
    write_outputs(&ad, &a.output, &names, &score, &sim_score, threshold, "scDoublet-atac")
}
