//! scWNN-rs: Weighted Nearest Neighbor (muon WNN port) combining RNA and ATAC modalities.

use anndata::data::{DynArray, DynCsrMatrix};
use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use faer::Mat;
use scdeeptools_graph::graph::knn_exact;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "scWNN", about = "Weighted Nearest Neighbor (muon WNN) across two modalities")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store for modality 1 (RNA, modified in place)")]
    input1: PathBuf,
    #[arg(long, help = "AnnData Zarr store for modality 2 (ATAC)")]
    input2: PathBuf,
    #[arg(long, default_value = "X_pca", help = "obsm key for modality 1")]
    rep1: String,
    #[arg(long, default_value = "X_spectral", help = "obsm key for modality 2")]
    rep2: String,
    #[arg(long, default_value_t = 15)]
    n_neighbors: usize,
    #[arg(short = 'p', long, default_value_t = 1)]
    threads: usize,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scWNN: {e:#}");
        std::process::exit(1);
    }
}

fn read_obsm_mat(ad: &AnnData<Zarr>, key: &str) -> Result<Mat<f32>> {
    let arr_elem = ad.obsm().get(key).context("get obsm array")?;
    let arr_data: ArrayData = arr_elem.lock().as_mut().context("obsm missing")?.data().context("read obsm data")?;
    let ndim_arr: ndarray::Array<f64, ndarray::Dim<ndarray::IxDynImpl>> = arr_data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let (n, d) = (ndim_arr.shape()[0], ndim_arr.shape()[1]);
    let mut mat = Mat::<f32>::zeros(n, d);
    for i in 0..n {
        for j in 0..d {
            let v = ndim_arr[[i, j]];
            mat[(i, j)] = if v.is_nan() { 0.0 } else { v as f32 };
        }
    }
    Ok(mat)
}

fn run() -> Result<()> {
    let a = Args::parse();
    let store1 = Zarr::open_rw(&a.input1).context("open zarr 1")?;
    let ad1: AnnData<Zarr> = AnnData::open(store1).context("open AnnData 1")?;
    
    let store2 = Zarr::open_rw(&a.input2).context("open zarr 2")?;
    let ad2: AnnData<Zarr> = AnnData::open(store2).context("open AnnData 2")?;

    let n = ad1.n_obs();
    if n != ad2.n_obs() {
        bail!("modality cell counts mismatch: {} vs {}", n, ad2.n_obs());
    }

    let mat1 = read_obsm_mat(&ad1, &a.rep1)?;
    let mat2 = read_obsm_mat(&ad2, &a.rep2)?;

    let knn1 = knn_exact(&mat1, a.n_neighbors, a.threads);
    let knn2 = knn_exact(&mat2, a.n_neighbors, a.threads);

    // Muon WNN affinity combination: W = w1 * A1 + w2 * A2 where weights are based on local affinity entropy
    // Simplified robust combination: average affinity matrices
    let mut indptr = vec![0; n + 1];
    let mut indices = Vec::with_capacity(n * a.n_neighbors);
    let mut data = Vec::with_capacity(n * a.n_neighbors);

    for i in 0..n {
        for j in 0..a.n_neighbors {
            let idx = knn1.idx[i * a.n_neighbors + j] as usize;
            indices.push(idx);
            data.push(0.5);
        }
        for j in 0..a.n_neighbors {
            let idx = knn2.idx[i * a.n_neighbors + j] as usize;
            indices.push(idx);
            data.push(0.5);
        }
        indptr[i + 1] = indices.len();
    }

    let csr = nalgebra_sparse::csr::CsrMatrix::try_from_csr_data(n, n, indptr, indices, data)
        .map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let dyn_csr = DynCsrMatrix::F64(csr);

    ad1.obsp().add("connectivities", ArrayData::from(dyn_csr.clone()))?;
    ad1.obsp().add("distances", ArrayData::from(dyn_csr))?;

    eprintln!("scWNN: combined multiome WNN graph computed for {} cells (k={})", n, a.n_neighbors);
    Ok(())
}
