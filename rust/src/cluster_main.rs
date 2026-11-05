//! scCluster-rs: Leiden clustering on connectivities graph.

use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use polars::prelude::{IntoColumn, NamedFrom, Series};
use scdeeptools_graph::cluster::leiden;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "scCluster", about = "Leiden clustering on AnnData connectivities graph")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store (modified in place)")]
    input: PathBuf,
    #[arg(long, default_value = "neighbors_connectivities", help = "obsp key of the graph to cluster")]
    graph: String,
    #[arg(long, default_value = "leiden", help = "obs column to write")]
    key_added: String,
    #[arg(long, default_value_t = 1.0)]
    resolution: f64,
    #[arg(long, default_value_t = 0)]
    seed: u64,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scCluster: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let store = Zarr::open_rw(&a.input).context("open zarr read/write")?;
    let ad: AnnData<Zarr> = AnnData::open(store).context("open AnnData")?;
    let n = ad.n_obs();

    let conn_elem = ad.obsp().get(&a.graph).with_context(|| format!("obsp key '{}' not found", a.graph))?;
    let conn_data: ArrayData = conn_elem.lock().as_mut().context("connectivities missing")?.data().context("read connectivities data")?;
    let dyn_csr: anndata::data::DynCsrMatrix = conn_data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;
    
    // Extract CsrMatrix<f32> from DynCsrMatrix
    let csr = match dyn_csr {
        anndata::data::DynCsrMatrix::F64(m) => {
            let (nr, nc) = (m.nrows(), m.ncols());
            let offsets = m.row_offsets().to_vec();
            let cols = m.col_indices().to_vec();
            let vals: Vec<f32> = m.values().iter().map(|&v| v as f32).collect();
            nalgebra_sparse::csr::CsrMatrix::try_from_csr_data(nr, nc, offsets, cols, vals).unwrap()
        }
        anndata::data::DynCsrMatrix::F32(m) => m,
        _ => bail!("unsupported connectivities matrix type"),
    };

    let labels = leiden(&csr, a.resolution, -1, a.seed, 0);

    let obs_df = {
        let mut guard = ad.get_obs().lock();
        let elem = guard.as_mut().context("obs missing")?;
        elem.data().context("read obs")?.clone()
    };

    let cluster_str: Vec<String> = labels.iter().map(|&l| l.to_string()).collect();
    let mut obs_df = obs_df;
    let s: Series = Series::new(a.key_added.as_str().into(), cluster_str);
    obs_df.with_column(s.into_column()).context("add clusters")?;
    ad.set_obs(obs_df)?;

    let n_clusters = labels.iter().filter(|&&l| l != u32::MAX).max().copied().map(|v| v + 1).unwrap_or(0);
    eprintln!("scCluster: computed {} Leiden clusters at resolution {} for {} cells", n_clusters, a.resolution, n);
    Ok(())
}
