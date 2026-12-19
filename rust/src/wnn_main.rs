//! cellWNN-rs: port of `muon.pp.neighbors` (weighted nearest neighbours) for two modalities.
//!
//! Inputs are two AnnData Zarr stores; cells are intersected by barcode and kept in
//! store-1 order. Output is a new Zarr with `obsp/wnn_connectivities`, `obsp/wnn_distances`,
//! `obs/{name1}_weight`, `obs/{name2}_weight` and copies of both embeddings in `obsm`.
//!
//! Steps follow muon exactly: per-modality 15-NN graph (self stored first), kernel
//! bandwidth from the 20 least-overlapping Jaccard neighbours (Euclidean tie-break),
//! cross-modality affinity ratios -> softmax weights, union of both 200-NN candidate
//! sets, weighted exp kernel, keep the n_neighbors+1 smallest, UMAP fuzzy connectivities.
//!
//! Unlike muon, each modality row is L2-normalised first by default (Seurat l2.norm=TRUE);
//! `--no-l2-norm` restores the muon behaviour.

use anndata::data::{DataFrameIndex, DynCsrMatrix};
use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{DataFrame, NamedFrom, Series};
use rayon::prelude::*;
use celltools_graph::decisions::Decisions;
use celltools_graph::graph::{auto_k, knn_exact, parse_k, umap_fuzzy, Knn, KSpec};
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use std::collections::HashMap;
use std::path::PathBuf;
use std::time::Instant;

const EPS: f64 = 1e-4;

#[derive(Parser, Debug)]
#[command(name = "cellWNN", about = "Weighted Nearest Neighbor (muon WNN) across two modalities")]
struct Args {
    #[arg(long, help = "AnnData Zarr store, modality 1 (RNA)")]
    input1: PathBuf,
    #[arg(long, help = "AnnData Zarr store, modality 2 (ATAC)")]
    input2: PathBuf,
    #[arg(long, default_value = "X_pca")]
    rep1: String,
    #[arg(long, default_value = "X_spectral")]
    rep2: String,
    #[arg(long, help = "Use only the first N dims of rep1 (default: all), or auto-elbow / auto-jackstraw for an X_pca rep1 (see cellNeighbors --n-dims)")]
    n_dims1: Option<String>,
    #[arg(long, help = "Use only the first N dims of rep2 (default: all), or auto-elbow / auto-jackstraw for an X_pca rep2")]
    n_dims2: Option<String>,
    #[arg(long, help = "Do not L2-normalise each cell's embedding row per modality (default: normalise, as Seurat l2.norm=TRUE; use for muon parity)")]
    no_l2_norm: bool,
    #[arg(long, help = "muon-style kernels instead of Seurat's: random-cell bandwidth, no nearest-distance offset, no ratio clip (default: Seurat FindMultiModalNeighbors kernels; combine with --no-l2-norm for muon parity)")]
    muon: bool,
    #[arg(long, default_value = "rna", help = "Name used for the weight column of modality 1")]
    name1: String,
    #[arg(long, default_value = "atac", help = "Name used for the weight column of modality 2")]
    name2: String,
    #[arg(short, long, help = "Output Zarr store (created)")]
    output: PathBuf,
    #[arg(short = 'k', long, default_value = "15", help = "Neighbours per cell in the WNN graph (self not counted), or auto (Scrublet's rule round(0.5 sqrt(n_shared_cells)), at least 5, below --n-multineighbors; the chosen k goes to stderr)")]
    n_neighbors: String,
    #[arg(long, default_value_t = 20)]
    n_bandwidth_neighbors: usize,
    #[arg(long, default_value_t = 200)]
    n_multineighbors: usize,
    #[arg(long, env = "CELLTOOLS_SEED", default_value = "0", value_parser = celltools_graph::seed::parse, help = "Seed for the kernel bandwidth RNG")]
    seed: u64,
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellWNN: {e:#}");
        std::process::exit(1);
    }
}

struct Store {
    names: Vec<String>,
    rep: Mat<f32>,
}

fn read_store(path: &PathBuf, rep: &str, n_dims: Option<&str>) -> Result<Store> {
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open_rw(path).with_context(|| format!("open {}", path.display()))?)
        .context("open AnnData")?;
    let names = ad.obs_names().into_vec();
    let elem = ad.obsm().get(rep).with_context(|| format!("obsm key '{rep}' not found in {}", path.display()))?;
    let data: ArrayData = elem.lock().as_mut().context("obsm missing")?.data().context("read obsm")?;
    let arr: ndarray::ArrayD<f64> = data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let (n, d) = (arr.shape()[0], celltools_graph::npcs::resolve_n_dims(&ad, rep, n_dims, arr.shape()[1])?);
    let mut m = Mat::<f32>::zeros(n, d);
    for i in 0..n {
        for j in 0..d {
            m[(i, j)] = arr[[i, j]] as f32;
        }
    }
    Ok(Store { names, rep: m })
}

fn euclid(x: &Mat<f32>, a: usize, b: usize) -> f64 {
    let mut s = 0f64;
    for c in 0..x.ncols() {
        let d = x[(a, c)] as f64 - x[(b, c)] as f64;
        s += d * d;
    }
    s.sqrt()
}

/// Scale every row to unit L2 norm in place (f64 accumulation). All-zero rows stay zero.
fn l2_normalize_rows(x: &mut Mat<f32>) {
    for r in 0..x.nrows() {
        let ss: f64 = (0..x.ncols()).map(|c| (x[(r, c)] as f64).powi(2)).sum();
        if ss > 0.0 {
            let inv = (1.0 / ss.sqrt()) as f32;
            for c in 0..x.ncols() {
                x[(r, c)] *= inv;
            }
        }
    }
}

/// Per-modality state.
struct Modality {
    x: Mat<f32>,
    /// 15-NN, self excluded (muon's `.nonzero()` drops the explicit self zero).
    knn: Knn,
    /// 200-NN candidates, self excluded.
    multi: Knn,
    sigma: Vec<f64>,
    /// Distance to the nearest neighbour (smallest positive entry of the 15-NN row).
    nn: Vec<f64>,
}

/// Kernel bandwidth: mean Euclidean distance from each cell to `n_bw` cells drawn by a seeded
/// splitmix64 stream (self included, as in muon's result). See notes: muon's NN-descent over
/// cell indices with its Jaccard metric degenerates to arbitrary cells, so its sigma is a
/// global-scale distance, not a local Jaccard neighbourhood.
fn bandwidth(x: &Mat<f32>, n_bw: usize, seed: u64) -> Vec<f64> {
    let n = x.nrows();
    (0..n)
        .into_par_iter()
        .map(|i| {
            let mut st = seed ^ (i as u64).wrapping_mul(0x9E3779B97F4A7C15);
            let mut sum = 0f64;
            for _ in 0..n_bw - 1 {
                st = st.wrapping_add(0x9E3779B97F4A7C15);
                let mut z = st;
                z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
                z ^= z >> 31;
                sum += euclid(x, i, (z % n as u64) as usize);
            }
            sum / n_bw as f64
        })
        .collect()
}

/// Seurat `SNN_SmallestNonzero_Dist` bandwidth: sigma_i = mean over the k_snn cells with the smallest non-zero shared-neighbour
/// count with cell i (ties included, then the largest k_snn kept) of max(||x_c - x_i|| - nn_i, 0). Neighbour lists are self + `knn`.
fn seurat_sigma(x: &Mat<f32>, knn: &Knn, nn: &[f64], k_snn: usize) -> Vec<f64> {
    let (n, kk) = (x.nrows(), knn.k);
    let list = |i: usize| std::iter::once(i as u32).chain(knn.idx[i * kk..(i + 1) * kk].iter().copied());
    let mut inv: Vec<Vec<u32>> = vec![Vec::new(); n];
    for i in 0..n {
        for m in list(i) {
            inv[m as usize].push(i as u32);
        }
    }
    (0..n)
        .into_par_iter()
        .map(|i| {
            let mut shared: HashMap<u32, u32> = HashMap::new();
            for m in list(i) {
                for &c in &inv[m as usize] {
                    *shared.entry(c).or_insert(0) += 1;
                }
            }
            let mut e: Vec<(u32, u32)> = shared.into_iter().map(|(c, s)| (s, c)).collect();
            e.sort_unstable();
            let n_i = k_snn.min(e.len());
            if n_i == 0 {
                return 0.0;
            }
            let thr = e[n_i - 1].0;
            let mut d: Vec<f64> = e.iter().take_while(|t| t.0 <= thr).map(|&(_, c)| (euclid(x, i, c as usize) - nn[i]).max(0.0)).collect();
            if d.len() > n_i {
                d.sort_by(|a, b| b.partial_cmp(a).unwrap());
                d.truncate(n_i);
            }
            d.iter().sum::<f64>() / d.len() as f64
        })
        .collect()
}

/// theta_i = exp(-max(||x_i - mean(x over graph neighbours)|| - nn_i, 0) / (sigma_i - nn_i)), with nn_i the
/// distance to the nearest neighbour of cell i in `x`'s own modality (muon `pp.neighbors`).
fn theta(x: &Mat<f32>, graph: &Knn, sigma: &[f64], nn: &[f64], i: usize, seurat: bool) -> f64 {
    let k = graph.k;
    let mut r = vec![0f64; x.ncols()];
    for &j in &graph.idx[i * k..(i + 1) * k] {
        for c in 0..x.ncols() {
            r[c] += x[(j as usize, c)] as f64;
        }
    }
    let mut s = 0f64;
    for c in 0..x.ncols() {
        let d = x[(i, c)] as f64 - r[c] / k as f64;
        s += d * d;
    }
    let den = if seurat { sigma[i] } else { sigma[i] - nn[i] };
    (-(s.sqrt() - nn[i]).max(0.0) / den.max(1e-12)).exp()
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellWNN", a.verbose.count);
    let seurat = !a.muon;
    let t0 = Instant::now();
    let pool = rayon::ThreadPoolBuilder::new().num_threads(a.threads.max(1)).build()?;

    let s1 = read_store(&a.input1, &a.rep1, a.n_dims1.as_deref())?;
    let s2 = read_store(&a.input2, &a.rep2, a.n_dims2.as_deref())?;
    let pos2: HashMap<&str, usize> = s2.names.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
    let (mut rows1, mut rows2, mut names) = (Vec::new(), Vec::new(), Vec::new());
    for (i, b) in s1.names.iter().enumerate() {
        let finite = |m: &Mat<f32>, r: usize| (0..m.ncols()).all(|c| m[(r, c)].is_finite());
        if let Some(&j) = pos2.get(b.as_str()).filter(|&&j| finite(&s1.rep, i) && finite(&s2.rep, j)) {
            rows1.push(i);
            rows2.push(j);
            names.push(b.clone());
        }
    }
    let n = names.len();
    if v.enabled(Level::High) {
        v.high(format_args!("RNA rep {}x{}, ATAC rep {}x{}", s1.rep.nrows(), s1.rep.ncols(), s2.rep.nrows(), s2.rep.ncols()));
    }
    if n <= a.n_multineighbors {
        bail!("only {n} shared barcodes; need more than --n-multineighbors ({})", a.n_multineighbors);
    }
    eprintln!("cellWNN: {} / {} RNA and {} ATAC cells shared", n, s1.names.len(), s2.names.len());
    v.lap("read and match");
    let nk = match parse_k(&a.n_neighbors)? {
        KSpec::Fixed(k) => k,
        KSpec::Auto => {
            let k = auto_k(n).min(a.n_multineighbors.saturating_sub(1)).max(2);
            eprintln!("cellWNN: -k auto -> k={k} neighbours per cell (self not counted), round(0.5 sqrt({n})) floored at 5");
            k
        }
    };
    if nk < 2 || nk >= a.n_multineighbors {
        bail!("-k ({nk}) must be at least 2 and below --n-multineighbors ({})", a.n_multineighbors);
    }
    let l2 = !a.no_l2_norm;
    v.medium(format_args!("k={nk}, {} multineighbors, mode {}, L2 norm {}", a.n_multineighbors, if seurat { "seurat" } else { "muon" }, if l2 { "on" } else { "off" }));
    v.medium(format_args!("seed = {}", a.seed));

    let subset = |m: &Mat<f32>, rows: &[usize]| {
        let mut o = Mat::<f32>::zeros(rows.len(), m.ncols());
        for (r, &i) in rows.iter().enumerate() {
            for c in 0..m.ncols() {
                o[(r, c)] = m[(i, c)];
            }
        }
        o
    };
    let mods: Vec<Modality> = pool.install(|| {
        [subset(&s1.rep, &rows1), subset(&s2.rep, &rows2)]
            .into_iter()
            .map(|mut x| {
                if l2 {
                    l2_normalize_rows(&mut x);
                }
                // One search; the nk-neighbour list is the prefix of the sorted multineighbor list.
                let multi = knn_exact(&x, a.n_multineighbors, a.threads);
                let knn = multi.prefix(if seurat { nk - 1 } else { nk });
                let nn: Vec<f64> = (0..x.nrows())
                    .map(|i| {
                        knn.dist[i * knn.k..(i + 1) * knn.k].iter().map(|&d| d as f64).filter(|&d| d > 0.0).fold(f64::INFINITY, f64::min)
                    })
                    .map(|d| if d.is_finite() { d } else { 0.0 })
                    .collect();
                let sigma = if seurat { seurat_sigma(&x, &knn, &nn, nk) } else { bandwidth(&x, a.n_bandwidth_neighbors, a.seed) };
                Modality { x, knn, multi, sigma, nn }
            })
            .collect()
    });
    eprintln!("cellWNN: per-modality kNN + bandwidth {:.1}s", t0.elapsed().as_secs_f64());
    v.lap("per-modality kNN and bandwidth");

    // Cross-modality affinity ratios -> softmax weights.
    let weights: Vec<[f64; 2]> = pool.install(|| {
        (0..n)
            .into_par_iter()
            .map(|i| {
                let mut ratio = [0f64; 2];
                for m in 0..2 {
                    let own = theta(&mods[m].x, &mods[m].knn, &mods[m].sigma, &mods[m].nn, i, seurat);
                    let other = theta(&mods[m].x, &mods[1 - m].knn, &mods[m].sigma, &mods[m].nn, i, seurat);
                    ratio[m] = own / (other + EPS);
                    if seurat {
                        ratio[m] = ratio[m].clamp(0.0, 200.0);
                    }
                }
                let mx = ratio[0].max(ratio[1]);
                let e = [(ratio[0] - mx).exp(), (ratio[1] - mx).exp()];
                [e[0] / (e[0] + e[1]), e[1] / (e[0] + e[1])]
            })
            .collect()
    });
    v.lap("cross-modality weights");

    // Weighted kernel on the union of both candidate sets; keep the k+1 smallest.
    let k = nk + 1;
    let rows: Vec<(Vec<u32>, Vec<f32>)> = pool.install(|| {
        (0..n)
            .into_par_iter()
            .map(|i| {
                let mut cand: Vec<u32> = Vec::with_capacity(2 * a.n_multineighbors);
                for m in &mods {
                    cand.extend_from_slice(&m.multi.idx[i * m.multi.k..(i + 1) * m.multi.k]);
                }
                cand.sort_unstable();
                cand.dedup();
                // Self first at distance 0 (muon keeps self as the first neighbour); umap_fuzzy drops column 0.
                cand.insert(0, i as u32);
                let mut sc: Vec<(f64, u32)> = cand
                    .iter()
                    .map(|&j| {
                        if j as usize == i {
                            return (0.0, j);
                        }
                        let mut s = 0f64;
                        for (m, w) in mods.iter().zip(weights[i]) {
                            let d = if seurat { (euclid(&m.x, i, j as usize) - m.nn[i]).max(0.0) } else { euclid(&m.x, i, j as usize) };
                            s += (-d / m.sigma[i]).exp() * w;
                        }
                        ((0.5 * (1.0 - s)).max(0.0).sqrt(), j)
                    })
                    .collect();
                sc.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap().then(a.1.cmp(&b.1)));
                sc.truncate(k);
                (sc.iter().map(|x| x.1).collect(), sc.iter().map(|x| x.0 as f32).collect())
            })
            .collect()
    });
    let idx: Vec<u32> = rows.iter().flat_map(|r| r.0.iter().copied()).collect();
    let dist: Vec<f32> = rows.iter().flat_map(|r| r.1.iter().copied()).collect();
    let conn = umap_fuzzy(n, k, &idx, &dist);
    v.lap("kernel and fuzzy graph");

    // wnn_distances: the k stored entries per row, columns sorted.
    let mut offsets = vec![0usize; n + 1];
    let (mut cols, mut vals) = (Vec::with_capacity(n * k), Vec::with_capacity(n * k));
    for (i, (ri, rd)) in rows.iter().enumerate() {
        let mut p: Vec<(u32, f32)> = ri.iter().copied().zip(rd.iter().copied()).collect();
        p.sort_unstable_by_key(|x| x.0);
        for (j, d) in p {
            cols.push(j as usize);
            vals.push(d);
        }
        offsets[i + 1] = cols.len();
    }
    let dist_csr = CsrMatrix::try_from_csr_data(n, n, offsets, cols, vals).map_err(|e| anyhow::anyhow!("{e:?}"))?;

    celltools_graph::store::prepare_output(&a.output)?;
    let out: AnnData<Zarr> = AnnData::new(&a.output).context("create output zarr")?;
    out.set_obs_names(DataFrameIndex::from(names))?;
    out.set_obs(DataFrame::new(
        n,
        vec![
            Series::new(format!("{}_weight", a.name1).into(), weights.iter().map(|w| w[0]).collect::<Vec<f64>>()).into(),
            Series::new(format!("{}_weight", a.name2).into(), weights.iter().map(|w| w[1]).collect::<Vec<f64>>()).into(),
        ],
    )?)?;
    for (key, m) in [(&a.rep1, &mods[0].x), (&a.rep2, &mods[1].x)] {
        let arr = ndarray::Array2::from_shape_fn((m.nrows(), m.ncols()), |(i, j)| m[(i, j)] as f64);
        out.obsm().add(key, ArrayData::from(arr))?;
    }
    out.obsp().add("wnn_connectivities", ArrayData::from(DynCsrMatrix::F32(conn)))?;
    out.obsp().add("wnn_distances", ArrayData::from(DynCsrMatrix::F32(dist_csr)))?;
    v.lap("write output");

    let mut dec = Decisions::new("cellWNN", "graph");
    dec.diagnostic("seed", a.seed);
    dec.count("cells", n);
    dec.write(&a.output)?;

    eprintln!(
        "cellWNN: {} cells, k={}, l2_norm={}, total {:.1}s",
        n,
        nk,
        if l2 { "on" } else { "off" },
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn l2_normalize_rows_unit_norm_zero_row_stays_zero() {
        let mut m = Mat::<f32>::zeros(3, 2);
        m[(0, 0)] = 3.0;
        m[(0, 1)] = 4.0;
        m[(2, 0)] = -2.0;
        m[(2, 1)] = 1e-3;
        l2_normalize_rows(&mut m);
        assert!((m[(0, 0)] - 0.6).abs() < 1e-6 && (m[(0, 1)] - 0.8).abs() < 1e-6);
        assert_eq!((m[(1, 0)], m[(1, 1)]), (0.0, 0.0));
        let n2: f64 = (0..2).map(|c| (m[(2, c)] as f64).powi(2)).sum();
        assert!((n2 - 1.0).abs() < 1e-6);
    }
}
