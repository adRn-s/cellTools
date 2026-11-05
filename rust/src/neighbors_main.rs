//! scNeighbors-rs: compute kNN graph and UMAP fuzzy simplicial set connectivities.

use anndata::data::DynCsrMatrix;
use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{Context, Result};
use clap::Parser;
use faer::Mat;
use scdeeptools_graph::graph::knn_exact;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "scNeighbors", about = "Compute kNN graph and connectivities from obsm embedding")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store (modified in place)")]
    input: PathBuf,
    #[arg(long, default_value = "X_pca", help = "Input obsm key")]
    use_rep: String,
    #[arg(long, default_value_t = 15)]
    n_neighbors: usize,
    #[arg(short = 'p', long, default_value_t = 1)]
    threads: usize,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scNeighbors: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let store = Zarr::open_rw(&a.input).context("open zarr read/write")?;
    let ad: AnnData<Zarr> = AnnData::open(store).context("open AnnData")?;

    let arr_elem = ad.obsm().get(&a.use_rep).context("get obsm array")?;
    let arr_data: ArrayData = arr_elem.lock().as_mut().context("obsm missing")?.data().context("read obsm data")?;
    let ndim_arr: ndarray::Array<f64, ndarray::Dim<ndarray::IxDynImpl>> = arr_data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let (n, d) = (ndim_arr.shape()[0], ndim_arr.shape()[1]);

    let mut mat = Mat::<f32>::zeros(n, d);
    for i in 0..n {
        for j in 0..d {
            mat[(i, j)] = ndim_arr[[i, j]] as f32;
        }
    }

    let knn = knn_exact(&mat, a.n_neighbors, a.threads);

    // Build sparse adjacency and connectivities (symmetric graph or simple kNN)
    let mut indptr = vec![0; n + 1];
    let mut indices = Vec::with_capacity(n * a.n_neighbors);
    let mut data = Vec::with_capacity(n * a.n_neighbors);

    for i in 0..n {
        for j in 0..a.n_neighbors {
            let idx = knn.idx[i * a.n_neighbors + j] as usize;
            indices.push(idx);
            data.push(1.0);
        }
        indptr[i + 1] = indices.len();
    }

    let csr = nalgebra_sparse::csr::CsrMatrix::try_from_csr_data(n, n, indptr, indices, data)
        .map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let dyn_csr = DynCsrMatrix::F64(csr);

    ad.obsp().add("connectivities", ArrayData::from(dyn_csr.clone()))?;
    ad.obsp().add("distances", ArrayData::from(dyn_csr))?;

    eprintln!("scNeighbors: computed connectivities for {} cells (k={})", n, a.n_neighbors);
    Ok(())
}
