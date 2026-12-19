//! cellSpectral-atac-rs: ATAC tile matrix → feature selection → cosine spectral embedding.
//! Cell QC is a separate step: cellQC-atac writes `obs/pass_qc`, the gate this tool uses.

use anndata::data::DynCsrMatrix;
use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use nalgebra_sparse::csr::CsrMatrix;
use celltools_graph::spectral::{n_features_message, parse_n_features, resolve_n_features_choice, select_features, spectral_cosine, DEFAULT_ITERS};
use celltools_graph::decisions::Decisions;
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "cellSpectral-atac", about = "Cosine spectral embedding on an ATAC tile Zarr")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store (modified in place)")]
    input: PathBuf,
    #[arg(long, default_value = "50000", help = "features for the embedding: a number, or auto[:F][,max=N] (those detected in at least a fraction F, default 0.005, of the cells passing QC, between 10000 and 1000000, lowered to N if given)")]
    n_features: String,
    #[arg(long, default_value_t = 0.005)]
    filter_quantile: f64,
    #[arg(long, default_value_t = 50)]
    n_comps: usize,
    #[arg(long, default_value_t = DEFAULT_ITERS as u64, value_parser = clap::value_parser!(u64).range(1..),
          help = "block power iterations. The leading ~10 components settle in 30, the trailing ones need more for the kNN graph to stop depending on --seed (SHARE-seq skin, overlap between seeds: 30 -> 0.37, 100 -> 0.70, 400 -> 0.99). Time is linear in this; agreement of the clusters with labels changed by 0.02 or less in our tests (slightly lower with more iterations on brain10k)")]
    iters: u64,
    #[arg(long, env = "CELLTOOLS_SEED", default_value = "0", value_parser = celltools_graph::seed::parse)]
    seed: u64,
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellSpectral-atac: {e:#}");
        std::process::exit(1);
    }
}

/// Re-types CSR values to u32 counts. The index and pointer buffers move without copying.
fn into_counts<T: Copy>(m: CsrMatrix<T>, conv: impl Fn(T) -> u32) -> Result<CsrMatrix<u32>> {
    let nrows = m.nrows();
    let ncols = m.ncols();
    let (row_offsets, col_indices, values) = m.disassemble();
    let values: Vec<u32> = values.into_iter().map(conv).collect();
    CsrMatrix::try_from_csr_data(nrows, ncols, row_offsets, col_indices, values).map_err(|e| anyhow::anyhow!("{e:?}"))
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellSpectral-atac", a.verbose.count);
    let spec = parse_n_features(&a.n_features).map_err(|e| anyhow::anyhow!(e))?;
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;
    let store = Zarr::open_rw(&a.input).context("open zarr read/write")?;
    let ad: AnnData<Zarr> = AnnData::open(store).context("open AnnData")?;
    let n = ad.n_obs();

    let obs_df = {
        let mut guard = ad.get_obs().lock();
        let elem = guard.as_mut().context("obs missing")?;
        elem.data().context("read obs")?.clone()
    };
    // The cell gate is cellQC-atac's: obs/pass_qc.
    let pass: Vec<bool> = {
        let col = obs_df.column("pass_qc").context("missing obs column 'pass_qc' (did cellQC-atac run?)")?;
        let b = col.cast(&polars::prelude::DataType::Boolean)?;
        b.bool()?.into_iter().map(|v| v.unwrap_or(false)).collect()
    };
    let passing_rows: Vec<usize> = (0..n).filter(|&i| pass[i]).collect();
    if passing_rows.is_empty() {
        bail!("no cells pass QC (obs/pass_qc is false for every cell)");
    }
    v.medium(format_args!("{} of {n} cells pass QC", passing_rows.len()));
    v.lap("read cells and QC gate");

    let x_data = {
        let mut guard = ad.get_x().lock();
        let elem = guard.as_mut().context("X missing")?;
        elem.data().context("read X")?
    };
    let dyn_x: DynCsrMatrix = x_data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;

    // Consumes the matrix: index buffers move without copies. Values keep the original f32 rounding path.
    let counts: CsrMatrix<u32> = match dyn_x {
        DynCsrMatrix::F32(m) => into_counts(m, |v| v.round().max(0.0) as u32)?,
        DynCsrMatrix::F64(m) => into_counts(m, |v| (v as f32).round().max(0.0) as u32)?,
        DynCsrMatrix::U32(m) => into_counts(m, |v| (v as f32).round().max(0.0) as u32)?,
        _ => bail!("unsupported X matrix type in Zarr"),
    };
    if v.enabled(Level::High) {
        v.high(format_args!("X: {n} cells x {} features, {} non-zero", counts.ncols(), counts.nnz()));
    }
    v.lap("read X");

    if !(0.0..0.5).contains(&a.filter_quantile) {
        bail!("--filter-quantile must be in [0, 0.5) (got {})", a.filter_quantile);
    }
    let choice = resolve_n_features_choice(spec, &counts, &pass);
    let n_features = choice.n;
    if let Some(msg) = n_features_message("cellSpectral-atac", &a.n_features, spec, &choice, &format!("{} cells passing QC", passing_rows.len())) {
        eprintln!("{msg}");
    }
    let mut dec = Decisions::new("cellSpectral-atac", "features");
    dec.diagnostic("seed", a.seed);
    dec.count("n_cells_pass", passing_rows.len());
    dec.resolve("n_features", n_features, if a.n_features.starts_with("auto") { "auto: most variable features detected in cells passing QC, within the bounds of --n-features" } else { "given" });
    let features = select_features(&counts, &pass, n_features, a.filter_quantile);
    v.medium(format_args!("{} features, filter quantile {}; {} components, {} iterations, seed {}", features.len(), a.filter_quantile, a.n_comps, a.iters, a.seed));
    let res = spectral_cosine(&counts, &passing_rows, &features, a.n_comps, true, a.seed, a.iters as usize);
    dec.diagnostic("eigenvalues", res.eigenvalues.clone());
    v.lap("spectral embedding");

    let k = res.eigenvalues.len();
    let mut full = ndarray::Array2::<f64>::from_elem((n, k), f64::NAN);
    for (out_i, &orig_i) in passing_rows.iter().enumerate() {
        for c in 0..k {
            full[[orig_i, c]] = res.embedding[(out_i, c)];
        }
    }
    ad.obsm().add("X_spectral", ArrayData::from(full))?;
    ad.uns()
        .add("spectral_eigenvalue", ArrayData::from(ndarray::Array1::from(res.eigenvalues.clone())))?;

    let tsv = a.input.with_extension("spectral.tsv");
    let mut f = std::io::BufWriter::new(std::fs::File::create(&tsv)?);
    writeln!(f, "component\teigenvalue\tgap")?;
    for c in 0..k {
        let next = res.eigenvalues.get(c + 1).copied().unwrap_or(0.0);
        writeln!(f, "{}\t{:.6}\t{:.6}", c + 1, res.eigenvalues[c], res.eigenvalues[c] - next)?;
    }
    dec.count("n_components", k);
    dec.write(&a.input)?;
    eprintln!("cellSpectral-atac: {} of {} cells pass QC, {} features, {} components", passing_rows.len(), n, features.len(), k);
    drop(ad);
    celltools_graph::store::drop_consolidated(&a.input)?;
    v.lap("write store");
    Ok(())
}
