//! cellEval-rs: clustering quality metrics (silhouette, ARI, NMI, modularity, Davies-Bouldin, Calinski-Harabasz).
//! Writes a `metric<TAB>value<TAB>note` TSV to stdout or `--output`.

use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use polars::prelude::DataFrame;
use celltools_graph::metrics::{ari, nmi, silhouette, modularity, davies_bouldin, calinski_harabasz};
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use celltools_graph::cluster::dyn_csr_to_csr;
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "cellEval", about = "Compute evaluation metrics (silhouette, ARI/NMI, modularity, DB, CH)")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store")]
    input: PathBuf,
    #[arg(long, default_value = "leiden", help = "obs column with cluster labels")]
    labels: String,
    #[arg(long, default_value = "X_pca", help = "obsm embedding for silhouette, db, ch")]
    use_rep: String,
    #[arg(long, help = "Use only the first N dims of the embedding, or auto-elbow / auto-asymptote / auto-jackstraw to take the count chosen for X_pca (elbow of uns/pca_variance_ratio, or uns/pca_n_pcs_jackstraw written by cellRNA --select-pcs)")]
    n_dims: Option<String>,
    #[arg(long, help = "obs column with reference labels (adds ARI and NMI)")]
    reference: Option<String>,
    #[arg(long, default_value = "silhouette,ari,nmi", help = "Comma-separated metrics to compute")]
    metrics: String,
    #[arg(long, default_value = "neighbors_connectivities", help = "obsp graph key for modularity")]
    graph: String,
    #[arg(short, long, help = "Output TSV (default: stdout)")]
    output: Option<PathBuf>,
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellEval: {e:#}");
        std::process::exit(1);
    }
}

fn column_labels(df: &DataFrame, name: &str) -> Result<Vec<Option<String>>> {
    let s = df.column(name).with_context(|| format!("obs column '{name}' not found"))?;
    Ok((0..s.len())
        .map(|i| match s.get(i) {
            Ok(v) if !v.is_null() && v.get_str() != Some("-1") => Some(v.get_str().map(str::to_string).unwrap_or_else(|| v.to_string().trim_matches('"').to_string())),
            _ => None,
        })
        .collect())
}

fn encode<'a>(it: impl Iterator<Item = &'a String>) -> Vec<usize> {
    let mut map: HashMap<&String, usize> = HashMap::new();
    it.map(|s| {
        let next = map.len();
        *map.entry(s).or_insert(next)
    })
    .collect()
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellEval", a.verbose.count);
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open_rw(&a.input).context("open zarr")?).context("open AnnData")?;
    let n = ad.n_obs();

    let obs: DataFrame = {
        let mut g = ad.get_obs().lock();
        g.as_mut().context("obs missing")?.data().context("read obs")?.clone()
    };
    if v.enabled(Level::High) {
        v.high(format_args!("obs: {} rows, {} columns", obs.height(), obs.width()));
    }
    v.lap("read obs");
    let lab = column_labels(&obs, &a.labels)?;
    let reference = a.reference.as_deref().map(|r| column_labels(&obs, r)).transpose()?;

    let req_metrics: HashSet<String> = a.metrics.split(',').map(|s| s.trim().to_lowercase()).collect();

    let mut out: Box<dyn Write> = match &a.output {
        Some(p) => Box::new(std::fs::File::create(p).with_context(|| format!("create {}", p.display()))?),
        None => Box::new(std::io::stdout()),
    };
    writeln!(out, "metric\tvalue\tnote")?;

    let mut label_map: HashMap<String, u32> = HashMap::new();
    let full_labels: Vec<u32> = lab.iter().map(|opt| {
        match opt {
            Some(s) => {
                let next = label_map.len() as u32;
                *label_map.entry(s.clone()).or_insert(next)
            }
            None => u32::MAX,
        }
    }).collect();

    let n_clusters = label_map.len();
    if n_clusters < 2 && (req_metrics.contains("silhouette") || req_metrics.contains("ari") || req_metrics.contains("nmi") || req_metrics.contains("db") || req_metrics.contains("ch")) {
        anyhow::bail!("need at least 2 clusters for {} (got {})", a.metrics, n_clusters);
    }
    writeln!(out, "n_cells\t{}\t{} cells total", n, a.labels)?;
    writeln!(out, "n_clusters\t{n_clusters}\t{}", a.labels)?;
    v.medium(format_args!("metrics {}; embedding '{}', graph '{}'", a.metrics, a.use_rep, a.graph));
    let need_emb = req_metrics.contains("silhouette") || req_metrics.contains("db") || req_metrics.contains("ch");
    if need_emb {
        let emb: ndarray::ArrayD<f64> = {
            let elem = ad.obsm().get(&a.use_rep).with_context(|| format!("obsm key '{}' not found", a.use_rep))?;
            let data: ArrayData = elem.lock().as_mut().context("obsm missing")?.data().context("read obsm")?;
            data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?
        };
        let d = celltools_graph::npcs::resolve_n_dims(&ad, &a.use_rep, a.n_dims.as_deref(), emb.shape()[1])?;

        let keep: Vec<usize> = (0..n).filter(|&i| lab[i].is_some() && (0..d).all(|c| emb[[i, c]].is_finite())).collect();
        v.medium(format_args!("{d} dims of '{}', {} cells kept for embedding metrics", a.use_rep, keep.len()));
        if keep.len() >= 2 {
            let codes = encode(keep.iter().map(|&i| lab[i].as_ref().unwrap()));
            let x: Vec<f32> = keep.iter().flat_map(|&i| (0..d).map(move |c| (i, c))).map(|(i, c)| emb[[i, c]] as f32).collect();
            let sub_labels: Vec<u32> = codes.iter().map(|&c| c as u32).collect();

            if req_metrics.contains("silhouette") {
                let (sil, _) = silhouette(&x, keep.len(), d, &sub_labels);
                writeln!(out, "silhouette\t{sil:.4}\t{} first {d} dims", a.use_rep)?;
            }
            if req_metrics.contains("db") {
                let db_val = davies_bouldin(&x, keep.len(), d, &sub_labels);
                writeln!(out, "db\t{db_val:.4}\tDavies-Bouldin index on {}", a.use_rep)?;
            }
            if req_metrics.contains("ch") {
                let ch_val = calinski_harabasz(&x, keep.len(), d, &sub_labels);
                writeln!(out, "ch\t{ch_val:.4}\tCalinski-Harabasz index on {}", a.use_rep)?;
            }
        }
    }
    v.lap("embedding metrics");

    if req_metrics.contains("modularity") {
        let conn_elem = ad.obsp().get(&a.graph).with_context(|| format!("modularity requires obsp key '{}' (set --graph)", a.graph))?;
        let conn_data: ArrayData = conn_elem.lock().as_mut().context("connectivities missing")?.data().context("read connectivities data")?;
        let dyn_csr: anndata::data::DynCsrMatrix = conn_data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;
        let csr = dyn_csr_to_csr(dyn_csr)?;
        let mod_val = modularity(&csr, &full_labels);
        writeln!(out, "modularity\t{mod_val:.4}\tgraph {}", a.graph)?;
        v.lap("modularity");
    }

    if req_metrics.contains("ari") || req_metrics.contains("nmi") {
        let (refl, rname) = match (reference, a.reference.as_deref()) {
            (Some(r), Some(name)) => (r, name),
            _ => bail!("ari/nmi require --reference <obs column>"),
        };
        let both: Vec<usize> = (0..n).filter(|&i| lab[i].is_some() && refl[i].is_some()).collect();
        v.medium(format_args!("{} cells with both labels", both.len()));
        if both.len() >= 2 {
                let pred = encode(both.iter().map(|&i| lab[i].as_ref().unwrap()));
                let truth = encode(both.iter().map(|&i| refl[i].as_ref().unwrap()));
                if req_metrics.contains("ari") {
                    writeln!(out, "ari\t{:.4}\tvs {rname}, {} cells", ari(&truth, &pred), both.len())?;
                }
                if req_metrics.contains("nmi") {
                    writeln!(out, "nmi\t{:.4}\tvs {rname}, {} cells", nmi(&truth, &pred), both.len())?;
                }
            }
        v.lap("ARI and NMI");
    }

    Ok(())
}
