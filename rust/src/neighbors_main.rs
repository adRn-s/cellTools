//! cellNeighbors-rs: kNN graph (exact or HNSW) + UMAP fuzzy connectivities from an obsm embedding.
//! Writes obsp/{key}_connectivities and obsp/{key}_distances (n_obs x n_obs; rows of
//! cells with a NaN embedding row are empty). `_distances` follows scanpy: directed kNN with
//! euclidean distances, self stored at 0 first, then neighbours ascending by distance (k+1 entries
//! per row, columns unsorted, written as non-canonical CSR). `-k` counts non-self neighbours, so
//! scanpy `n_neighbors=15` equals `-k 14`.

use anndata::data::{CsrNonCanonical, DynCsrMatrix, DynCsrNonCanonical};
use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use celltools_graph::graph::{auto_k, parse_k, KSpec, knn_distances, knn_exact, knn_graph_unweighted, knn_hnsw, knn_recall, umap_connectivities};
use celltools_graph::decisions::Decisions;
use std::path::PathBuf;
use std::time::Instant;

#[derive(Parser, Debug)]
#[command(name = "cellNeighbors", about = "Compute kNN graph and connectivities from obsm embedding")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store (modified in place)")]
    input: PathBuf,
    #[arg(long, default_value = "X_pca", help = "Input obsm key")]
    use_rep: String,
    #[arg(long, help = "Use only the first N dimensions (default: all), or auto-elbow / auto-asymptote / auto-jackstraw to take the count chosen for X_pca (elbow of uns/pca_variance_ratio, or uns/pca_n_pcs_jackstraw written by cellRNA --select-pcs)")]
    n_dims: Option<String>,
    #[arg(short = 'k', long, default_value = "15", help = "Non-self neighbours per cell, or auto (Scrublet's rule round(0.5 sqrt(n_cells)), at least 5; the chosen k goes to stderr). scanpy n_neighbors=N counts the cell itself, so scanpy n_neighbors=15 equals -k 14")]
    n_neighbors: String,
    #[arg(long, default_value = "exact", help = "exact (reproducible, default) or hnsw (approximate, NOT reproducible across runs: results may vary with thread scheduling)")]
    method: String,
    #[arg(long, default_value = "umap", help = "Edge weights: umap or binary")]
    weights: String,
    #[arg(long, default_value = "neighbors", help = "Output prefix: obsp/{key}_connectivities")]
    key: String,
    #[arg(long, default_value_t = 16)]
    hnsw_m: usize,
    #[arg(long, default_value_t = 200)]
    hnsw_ef_construction: usize,
    #[arg(long, default_value_t = 64)]
    hnsw_ef_search: usize,
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: usize,
    #[arg(long, help = "Also run exact kNN and report hnsw recall (hnsw only)")]
    compare_exact: bool,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellNeighbors: {e:#}");
        std::process::exit(1);
    }
}

/// Embed `sub` (rows = passing cells) back into an n x n CSR; other rows are empty.
fn expand(sub: &CsrMatrix<f32>, pass: &[usize], n: usize) -> Result<CsrMatrix<f32>> {
    let mut offsets = vec![0usize; n + 1];
    let mut cols = Vec::with_capacity(sub.nnz());
    let mut vals = Vec::with_capacity(sub.nnz());
    let mut next = 0usize; // position in `pass`
    for i in 0..n {
        if next < pass.len() && pass[next] == i {
            let row = sub.row(next);
            for (&j, &w) in row.col_indices().iter().zip(row.values()) {
                cols.push(pass[j]);
                vals.push(w);
            }
            next += 1;
        }
        offsets[i + 1] = cols.len();
    }
    CsrMatrix::try_from_csr_data(n, n, offsets, cols, vals).map_err(|e| anyhow::anyhow!("{e:?}"))
}

/// Embed `(offsets, cols, vals)` rows of the passing cells into an n x n non-canonical CSR, keeping
/// each row's order (scanpy `distances` layout); other rows are empty.
fn expand_dist(sub: (Vec<usize>, Vec<usize>, Vec<f32>), pass: &[usize], n: usize) -> CsrNonCanonical<f32> {
    let (off, scols, svals) = sub;
    let mut offsets = vec![0usize; n + 1];
    let mut cols = Vec::with_capacity(scols.len());
    let mut vals = Vec::with_capacity(svals.len());
    let mut next = 0usize;
    for i in 0..n {
        if next < pass.len() && pass[next] == i {
            for p in off[next]..off[next + 1] {
                cols.push(pass[scols[p]]);
                vals.push(svals[p]);
            }
            next += 1;
        }
        offsets[i + 1] = cols.len();
    }
    CsrNonCanonical::from_csr_data(n, n, offsets, cols, vals)
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellNeighbors", a.verbose.count);
    let store = Zarr::open_rw(&a.input).context("open zarr read/write")?;
    let ad: AnnData<Zarr> = AnnData::open(store).context("open AnnData")?;
    let n = ad.n_obs();

    let arr: ndarray::ArrayD<f64> = {
        let elem = ad.obsm().get(&a.use_rep).with_context(|| format!("obsm key '{}' not found", a.use_rep))?;
        let data: ArrayData = elem.lock().as_mut().context("obsm missing")?.data().context("read obsm")?;
        data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?
    };
    let d = celltools_graph::npcs::resolve_n_dims(&ad, &a.use_rep, a.n_dims.as_deref(), arr.shape()[1])?;
    let mut dec = Decisions::new("cellNeighbors", "graph");
    if let Some(spec) = a.n_dims.as_deref().filter(|s| s.starts_with("auto")) {
        dec.resolve("use_pcs", d, &format!("--n-dims {spec}: count chosen on the scree of {} (cellRNA --select-pcs, or computed from uns/pca_variance_ratio)", a.use_rep));
    }
    // Cells that failed QC upstream carry NaN rows; they are excluded from the graph.
    let pass: Vec<usize> = (0..n).filter(|&i| (0..d).all(|c| arr[[i, c]].is_finite())).collect();
    if pass.is_empty() {
        bail!("no cells with a finite embedding in '{}'", a.use_rep);
    }
    v.medium(format_args!("embedding '{}': {n} cells, {} with finite values, {d} dims", a.use_rep, pass.len()));
    v.lap("load embedding");
    let k = match parse_k(&a.n_neighbors)? {
        KSpec::Fixed(k) => k,
        KSpec::Auto => {
            let k = auto_k(pass.len());
            dec.resolve("n_neighbors", k, "round(0.5 sqrt(n_cells)) (Scrublet's rule), at least 5; non-self neighbours");
            eprintln!("cellNeighbors: -k auto -> k={k} non-self neighbours (scanpy n_neighbors={}), round(0.5 sqrt({})) floored at 5", k + 1, pass.len());
            k
        }
    };
    if k >= pass.len() {
        bail!("-k ({k}) must be < number of cells with a finite embedding ({})", pass.len());
    }
    v.medium(format_args!("k={k}, method {}, weights {}, {} threads", a.method, a.weights, a.threads));
    if v.enabled(Level::High) && a.method == "hnsw" {
        v.high(format_args!("hnsw: m={} ef_construction={} ef_search={}", a.hnsw_m, a.hnsw_ef_construction, a.hnsw_ef_search));
    }
    let mut mat = Mat::<f32>::zeros(pass.len(), d);
    for (r, &i) in pass.iter().enumerate() {
        for c in 0..d {
            let v = arr[[i, c]];
            mat[(r, c)] = if v.is_nan() { 0.0 } else { v as f32 };
        }
    }

    let t0 = Instant::now();
    let knn = match a.method.as_str() {
        "exact" => knn_exact(&mat, k, a.threads),
        "hnsw" => {
            eprintln!("cellNeighbors: --method hnsw is approximate and not reproducible across runs; use --method exact for reproducible kNN");
            knn_hnsw(&mat, k, a.hnsw_m, a.hnsw_ef_construction, a.hnsw_ef_search, a.threads)
        }
        m => bail!("--method must be exact or hnsw, got '{m}'"),
    };
    let build_s = t0.elapsed().as_secs_f64();
    v.lap("kNN build");
    if a.method == "hnsw" && a.compare_exact {
        let (mean, _) = knn_recall(&knn, &knn_exact(&mat, k, a.threads));
        eprintln!("cellNeighbors: hnsw recall@{} = {:.4}", k, mean);
    }

    let conn = match a.weights.as_str() {
        "umap" => umap_connectivities(&knn),
        "binary" => knn_graph_unweighted(&knn),
        w => bail!("--weights must be umap or binary, got '{w}'"),
    };
    let dist = knn_distances(&knn);
    v.lap("connectivities");

    let as_dyn = |m: CsrMatrix<f32>| DynCsrMatrix::F32(m);
    ad.obsp().add(&format!("{}_connectivities", a.key), ArrayData::from(as_dyn(expand(&conn, &pass, n)?)))?;
    ad.obsp().add(&format!("{}_distances", a.key), ArrayData::from(DynCsrNonCanonical::F32(expand_dist(dist, &pass, n))))?;
    v.lap("write obsp");

    eprintln!("cellNeighbors: {} graph, {} cells, k={}, d={}, {:.2}s", a.method, pass.len(), k, d, build_s);
    dec.count("cells", pass.len());
    dec.count("cells_without_embedding", n - pass.len());
    if pass.len() < n {
        dec.warn(format!("{} of {} cells have no finite '{}' and are left out of the graph", n - pass.len(), n, a.use_rep));
    }
    dec.diagnostic("k", k);
    dec.diagnostic("n_dims", d);
    dec.diagnostic("method", a.method.as_str());
    dec.diagnostic("weights", a.weights.as_str());
    dec.diagnostic("use_rep", a.use_rep.as_str());
    drop(ad);
    celltools_graph::store::drop_consolidated(&a.input)?;
    dec.write(&a.input)?;
    Ok(())
}
