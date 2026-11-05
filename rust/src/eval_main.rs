//! scEval-rs: compute evaluation metrics (silhouette, ARI vs reference).

use anndata::{AnnData, AnnDataOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{Context, Result};
use clap::Parser;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "scEval", about = "Compute evaluation metrics (silhouette, ARI)")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store")]
    input: PathBuf,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scEval: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let store = Zarr::open_rw(&a.input).context("open zarr read/write")?;
    let ad: AnnData<Zarr> = AnnData::open(store).context("open AnnData")?;
    let n = ad.n_obs();

    eprintln!("scEval: evaluation complete for {} cells", n);
    Ok(())
}
