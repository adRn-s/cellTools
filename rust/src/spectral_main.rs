//! scSpectral-rs: ATAC tile matrix → feature selection → cosine spectral embedding.

use anndata::data::DynCsrMatrix;
use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use nalgebra_sparse::csr::CsrMatrix;
use celltools_graph::metrics::mad_lower_bound;
use polars::prelude::DataFrame;
use celltools_graph::spectral::{n_features_message, parse_n_features, resolve_n_features_choice, select_features, spectral_cosine};
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "scSpectral", about = "Cosine spectral embedding on an ATAC tile Zarr")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store (modified in place)")]
    input: PathBuf,
    /// Cell filter: n_fragments >= this. "auto" derives it from the data
    /// (MAD lower bound on log1p n_fragments, k=3).
    #[arg(long, default_value = "1000")]
    min_fragments: String,
    /// Cell filter: TSS_enrichment >= this. "auto" derives it from the data
    /// (MAD lower bound on log1p TSS_enrichment, k=3).
    #[arg(long, default_value = "5")]
    min_tsse: String,
    #[arg(long, default_value = "50000", help = "features for the embedding: a number, or auto[:F][,max=N] (those detected in at least a fraction F, default 0.005, of the cells passing QC, between 10000 and 1000000, lowered to N if given)")]
    n_features: String,
    #[arg(long, default_value_t = 0.005)]
    filter_quantile: f64,
    #[arg(long, default_value_t = 50)]
    n_comps: usize,
    #[arg(long, default_value_t = 0)]
    seed: u64,
    #[arg(short = 'p', long, default_value_t = 4)]
    threads: usize,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scSpectral: {e:#}");
        std::process::exit(1);
    }
}

fn numeric_column(df: &DataFrame, name: &str) -> Result<Vec<f64>> {
    let s = df.column(name).with_context(|| format!("missing obs column '{name}' (did scQC run?)"))?;
    let cast = s.cast(&polars::prelude::DataType::Float64)?;
    let ca = cast.f64()?;
    Ok(ca.into_iter().map(|v| v.unwrap_or(f64::NAN)).collect())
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
    let n_frag = numeric_column(&obs_df, "n_fragments")?;
    let tsse = numeric_column(&obs_df, "TSS_enrichment")?;
    let log_nf: Vec<f64> = n_frag.iter().map(|&x| x.max(0.0).ln_1p()).collect();
    let log_tsse: Vec<f64> = tsse.iter().map(|&x| x.max(0.0).ln_1p()).collect();
    // Gate in log space: "auto" is the MAD lower bound (no round-trip, no clamp needed).
    let log_min_fragments = if a.min_fragments == "auto" {
        let t = mad_lower_bound(&log_nf, 3.0);
        eprintln!("scSpectral: auto min_fragments = {:.1} (MAD lower bound on log1p n_fragments)", t.exp_m1().max(0.0));
        t
    } else {
        a.min_fragments.parse::<f64>().with_context(|| format!("invalid --min-fragments '{}' (number or 'auto')", a.min_fragments))?.max(0.0).ln_1p()
    };
    let log_min_tsse = if a.min_tsse == "auto" {
        let t = mad_lower_bound(&log_tsse, 3.0);
        eprintln!("scSpectral: auto min_tsse = {:.2} (MAD lower bound on log1p TSS_enrichment)", t.exp_m1().max(0.0));
        t
    } else {
        a.min_tsse.parse::<f64>().with_context(|| format!("invalid --min-tsse '{}' (number or 'auto')", a.min_tsse))?.max(0.0).ln_1p()
    };
    let pass: Vec<bool> = (0..n).map(|i| log_nf[i] >= log_min_fragments && log_tsse[i] >= log_min_tsse).collect();
    let passing_rows: Vec<usize> = (0..n).filter(|&i| pass[i]).collect();
    if passing_rows.is_empty() {
        bail!("no cells pass QC (min_fragments={}, min_tsse={})", log_min_fragments.exp_m1(), log_min_tsse.exp_m1());
    }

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

    if !(0.0..0.5).contains(&a.filter_quantile) {
        bail!("--filter-quantile must be in [0, 0.5) (got {})", a.filter_quantile);
    }
    let choice = resolve_n_features_choice(spec, &counts, &pass);
    let n_features = choice.n;
    if let Some(msg) = n_features_message("scSpectral", &a.n_features, spec, &choice, &format!("{} cells passing QC", passing_rows.len())) {
        eprintln!("{msg}");
    }
    let features = select_features(&counts, &pass, n_features, a.filter_quantile);
    let res = spectral_cosine(&counts, &passing_rows, &features, a.n_comps, true, a.seed);

    let k = res.eigenvalues.len();
    let mut full = ndarray::Array2::<f64>::from_elem((n, k), f64::NAN);
    for (out_i, &orig_i) in passing_rows.iter().enumerate() {
        for c in 0..k {
            full[[orig_i, c]] = res.embedding[(out_i, c)];
        }
    }
    ad.obsm().add("X_spectral", ArrayData::from(full))?;
    let mut obs_out = obs_df.clone();
    obs_out.with_column({ use polars::prelude::NamedFrom; polars::prelude::Column::from(polars::prelude::Series::new("pass_qc".into(), pass.clone())) })?;
    ad.set_obs(obs_out)?;
    ad.uns()
        .add("spectral_eigenvalue", ArrayData::from(ndarray::Array1::from(res.eigenvalues.clone())))?;

    let tsv = a.input.with_extension("spectral.tsv");
    let mut f = std::io::BufWriter::new(std::fs::File::create(&tsv)?);
    writeln!(f, "component\teigenvalue\tgap")?;
    for c in 0..k {
        let next = res.eigenvalues.get(c + 1).copied().unwrap_or(0.0);
        writeln!(f, "{}\t{:.6}\t{:.6}", c + 1, res.eigenvalues[c], res.eigenvalues[c] - next)?;
    }
    eprintln!("scSpectral: {} of {} cells pass QC, {} features, {} components", passing_rows.len(), n, features.len(), k);
    drop(ad);
    celltools_graph::store::drop_consolidated(&a.input)?;
    Ok(())
}
