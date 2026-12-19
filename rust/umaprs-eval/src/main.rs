//! umaprs-layout: 2-D UMAP layout of a cellRNA zarr store with umap-rs (evaluation only).
//!
//! Reads `obsp/{key}_distances` (cellNeighbors layout: self first, then neighbours ascending, k+1
//! entries per row) and `obsm/{rep}` (only for the n x d `data` argument and the optional PCA init),
//! never writes to the store. The layout goes to `-o` as a float32 `.npy`; timings and the fitted
//! curve parameters go to stdout as one JSON line.
//!
//! umap-rs has no seed: the SGD draws negative samples from `rand::rng()` (OS-seeded ThreadRng) and
//! always runs parallel, so `--seed` only fixes the *initialisation* (`--init random`).

use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use ndarray::Array2;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;
use umap_rs::{EuclideanMetric, GraphParams, ManifoldParams, Metric, Optimizer, OptimizationParams, Umap, UmapConfig};

#[derive(Parser, Debug)]
#[command(name = "umaprs-layout", about = "umap-rs 2-D layout from a cellRNA zarr store (read only)")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store (opened read only)")]
    input: PathBuf,
    #[arg(long, default_value = "ct15", help = "kNN key: reads obsp/{key}_distances")]
    knn_key: String,
    #[arg(long, default_value = "X_pca", help = "obsm key used as the `data` argument and for --init pca")]
    use_rep: String,
    #[arg(short = 'k', long, help = "n_neighbors incl. self; the first k columns of the stored graph are used (default: all stored columns)")]
    n_neighbors: Option<usize>,
    #[arg(long, default_value_t = 0.1)]
    min_dist: f32,
    #[arg(long, default_value_t = 1.0)]
    spread: f32,
    #[arg(long, help = "override the fitted curve parameter a (umap-learn's find_ab_params value)")]
    a: Option<f32>,
    #[arg(long, help = "override the fitted curve parameter b")]
    b: Option<f32>,
    #[arg(long, help = "epochs (default: umap-rs rule, 500 if n <= 10000 else 200)")]
    epochs: Option<usize>,
    #[arg(long, default_value_t = 1.0)]
    learning_rate: f32,
    #[arg(long, default_value_t = 5)]
    negative_sample_rate: usize,
    #[arg(long, default_value = "random", help = "random | pca | npy:<file> (float32/64 n x 2, C order)")]
    init: String,
    #[arg(long, env = "CELLTOOLS_SEED", default_value = "0", value_parser = parse_seed, help = "seed of --init random, or `random` for an OS-entropy seed printed to stderr (the SGD itself cannot be seeded)")]
    seed: u64,
    #[arg(long, help = "seed of the SGD (serial, reproducible); needs a umap-rs with OptimizationParams.random_seed, built with --features sgd-seed")]
    sgd_seed: Option<u64>,
    #[arg(long, default_value_t = 0, help = "epochs per step_epochs() call; 0 = all epochs in one call, what Umap::fit does. umap-rs re-clones the tail embedding at the start of every call (see docs/benchmarks/umap_rs_eval.md)")]
    chunk: usize,
    #[arg(short = 'p', long, default_value_t = 4)]
    threads: usize,
    #[arg(short, long, help = "output .npy (float32, n x 2)")]
    output: PathBuf,
}

fn read_npy(path: &str, n: usize) -> Result<Array2<f32>> {
    let b = std::fs::read(path).with_context(|| format!("read {path}"))?;
    if &b[..6] != b"\x93NUMPY" {
        bail!("{path}: not an npy file");
    }
    let (hl, off) = if b[6] == 1 { (u16::from_le_bytes([b[8], b[9]]) as usize, 10) } else { (u32::from_le_bytes([b[8], b[9], b[10], b[11]]) as usize, 12) };
    let hdr = std::str::from_utf8(&b[off..off + hl])?;
    let f64s = hdr.contains("<f8");
    if !f64s && !hdr.contains("<f4") {
        bail!("{path}: dtype must be <f4 or <f8, header {hdr}");
    }
    if hdr.contains("True") {
        bail!("{path}: fortran order not supported");
    }
    let body = &b[off + hl..];
    let w = if f64s { 8 } else { 4 };
    let m = body.len() / w;
    if m != n * 2 {
        bail!("{path}: {m} values, expected {} (n x 2)", n * 2);
    }
    let v: Vec<f32> = (0..m)
        .map(|i| if f64s { f64::from_le_bytes(body[i * 8..i * 8 + 8].try_into().unwrap()) as f32 } else { f32::from_le_bytes(body[i * 4..i * 4 + 4].try_into().unwrap()) })
        .collect();
    Ok(Array2::from_shape_vec((n, 2), v)?)
}

fn write_npy(path: &PathBuf, a: &Array2<f32>) -> Result<()> {
    let mut h = format!("{{'descr': '<f4', 'fortran_order': False, 'shape': ({}, {}), }}", a.nrows(), a.ncols());
    while (10 + h.len() + 1) % 64 != 0 {
        h.push(' ');
    }
    h.push('\n');
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    f.write_all(b"\x93NUMPY\x01\x00")?;
    f.write_all(&(h.len() as u16).to_le_bytes())?;
    f.write_all(h.as_bytes())?;
    for v in a.iter() {
        f.write_all(&v.to_le_bytes())?;
    }
    Ok(())
}

fn read_vec<T: zarrs::array::ElementOwned>(store: &std::sync::Arc<zarrs::filesystem::FilesystemStore>, path: &str) -> Result<Vec<T>> {
    let arr = zarrs::array::Array::open(store.clone(), path).with_context(|| format!("open {path}"))?;
    let v: Vec<T> = arr.retrieve_array_subset(&arr.subset_all()).with_context(|| format!("read {path}"))?;
    Ok(v)
}

fn read_ints(store: &std::sync::Arc<zarrs::filesystem::FilesystemStore>, path: &str) -> Result<Vec<usize>> {
    let arr = zarrs::array::Array::open(store.clone(), path).with_context(|| format!("open {path}"))?;
    let dt = arr.data_type().to_string();
    Ok(match dt.split_whitespace().next().unwrap_or("") {
        "int32" => read_vec::<i32>(store, path)?.into_iter().map(|v| v as usize).collect(),
        "int64" => read_vec::<i64>(store, path)?.into_iter().map(|v| v as usize).collect(),
        "uint32" => read_vec::<u32>(store, path)?.into_iter().map(|v| v as usize).collect(),
        "uint64" => read_vec::<u64>(store, path)?.into_iter().map(|v| v as usize).collect(),
        t => bail!("{path}: unsupported integer dtype {t}"),
    })
}

fn read_raw_csr(root: &PathBuf, group: &str) -> Result<(Vec<usize>, Vec<usize>, Vec<f32>)> {
    let store = std::sync::Arc::new(zarrs::filesystem::FilesystemStore::new(root)?);
    let offs = read_ints(&store, &format!("{group}/indptr"))?;
    let cols = read_ints(&store, &format!("{group}/indices"))?;
    let darr = zarrs::array::Array::open(store.clone(), &format!("{group}/data"))?;
    let vals: Vec<f32> = match darr.data_type().to_string().split_whitespace().next().unwrap_or("") {
        "float32" => read_vec::<f32>(&store, &format!("{group}/data"))?,
        "float64" => read_vec::<f64>(&store, &format!("{group}/data"))?.into_iter().map(|v| v as f32).collect(),
        t => bail!("{group}/data: unsupported dtype {t}"),
    };
    Ok((offs, cols, vals))
}

/// Same as `celltools_graph::seed::parse` (this crate has its own workspace).
fn parse_seed(s: &str) -> Result<u64, String> {
    if s == "random" {
        let seed = rand::random::<u64>();
        eprintln!("seed = {seed} (random, from OS entropy)");
        return Ok(seed);
    }
    s.parse::<u64>().map_err(|_| format!("`{s}` is not an integer or `random`"))
}

fn main() {
    if let Err(e) = run() {
        eprintln!("umaprs-layout: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global().context("thread pool")?;
    let t_all = Instant::now();

    // ---- load (read only) ----
    let t0 = Instant::now();
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open(&a.input).context("open zarr read only")?).context("open AnnData")?;
    let n = ad.n_obs();
    let rep: ndarray::ArrayD<f64> = {
        let elem = ad.obsm().get(&a.use_rep).with_context(|| format!("obsm '{}' not found", a.use_rep))?;
        let data: ArrayData = elem.lock().as_mut().context("obsm")?.data().context("read obsm")?;
        data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?
    };
    let d = rep.shape()[1];
    let data = Array2::from_shape_fn((n, d), |(i, j)| rep[[i, j]] as f32);

    let dkey = format!("{}_distances", a.knn_key);
    // anndata-rs refuses to read cellNeighbors' distances as CSR (non-canonical: columns unsorted
    // within a row, but the element is tagged csr_matrix for scanpy). Read the raw arrays instead.
    let (offs, cols, vals) = read_raw_csr(&a.input, &format!("/obsp/{dkey}"))?;
    let stored = offs[1] - offs[0];
    for i in 0..n {
        if offs[i + 1] - offs[i] != stored {
            bail!("row {i} has {} entries, row 0 has {stored}: not a regular kNN graph", offs[i + 1] - offs[i]);
        }
        if cols[offs[i]] != i || vals[offs[i]] != 0.0 {
            bail!("row {i}: first entry is not self at distance 0 (scanpy order expected)");
        }
    }
    let k = a.n_neighbors.unwrap_or(stored);
    if k > stored || k < 2 {
        bail!("-k {k} must be in 2..={stored} (columns stored in obsp/{dkey})");
    }
    let mut knn_idx = Array2::<u32>::zeros((n, k));
    let mut knn_dst = Array2::<f32>::zeros((n, k));
    for i in 0..n {
        for j in 0..k {
            knn_idx[(i, j)] = cols[offs[i] + j] as u32;
            knn_dst[(i, j)] = vals[offs[i] + j];
        }
    }
    let load_s = t0.elapsed().as_secs_f64();

    // ---- init ----
    let init: Array2<f32> = match a.init.as_str() {
        "random" => {
            let mut rng = ChaCha8Rng::seed_from_u64(a.seed);
            Array2::from_shape_fn((n, 2), |_| rng.random_range(-10.0..10.0))
        }
        "pca" => Array2::from_shape_fn((n, 2), |(i, j)| data[(i, j)]),
        s if s.starts_with("npy:") => read_npy(&s[4..], n)?,
        s => bail!("--init must be random, pca or npy:<file>, got '{s}'"),
    };

    // ---- umap-rs ----
    let config = UmapConfig {
        n_components: 2,
        manifold: ManifoldParams { min_dist: a.min_dist, spread: a.spread, a: a.a, b: a.b },
        graph: GraphParams { n_neighbors: k, ..Default::default() },
        optimization: OptimizationParams { n_epochs: a.epochs, learning_rate: a.learning_rate, negative_sample_rate: a.negative_sample_rate, repulsion_strength: 1.0, #[cfg(feature = "sgd-seed")] random_seed: a.sgd_seed },
    };
    let epochs = a.epochs.unwrap_or(if n <= 10000 { 500 } else { 200 });
    let umap = Umap::new(config.clone());
    let metric = EuclideanMetric;

    let t1 = Instant::now();
    let manifold = umap.learn_manifold(data.view(), knn_idx.view(), knn_dst.view());
    let graph_s = t1.elapsed().as_secs_f64();
    let (ca, cb) = manifold.curve_params();
    let n_edges = manifold.graph().nnz();
    let w_sum: f64 = manifold.graph().data().iter().map(|&v| v as f64).sum();

    let t2 = Instant::now();
    let mut opt = Optimizer::new(manifold, init, epochs, &config, metric.metric_type());
    let setup_s = t2.elapsed().as_secs_f64();
    let t3 = Instant::now();
    let step = if a.chunk == 0 { epochs } else { a.chunk };
    while opt.remaining_epochs() > 0 {
        opt.step_epochs(step.min(opt.remaining_epochs()), &metric);
    }
    let sgd_s = t3.elapsed().as_secs_f64();
    let emb = opt.into_fitted(config).into_embedding();
    let fit_s = t1.elapsed().as_secs_f64();

    write_npy(&a.output, &emb)?;
    let nan = emb.iter().filter(|v| !v.is_finite()).count();
    println!(
        "{}",
        serde_json::json!({
            "tool": "umap-rs", "n": n, "k": k, "threads": a.threads, "epochs": epochs, "chunk": a.chunk, "init": a.init, "seed": a.seed,
            "min_dist": a.min_dist, "a": ca, "b": cb, "n_graph_edges": n_edges, "graph_weight_sum": w_sum, "non_finite": nan,
            "load_s": load_s, "graph_s": graph_s, "opt_setup_s": setup_s, "sgd_s": sgd_s, "fit_s": fit_s, "total_s": t_all.elapsed().as_secs_f64()
        })
    );
    Ok(())
}
