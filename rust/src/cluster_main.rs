//! scCluster-rs: Leiden clustering on connectivities graph.

use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use polars::prelude::{IntoColumn, NamedFrom, Series};
use celltools_graph::cluster::{leiden, leiden_hierarchical, resolution_sweep, parse_quality_type, dyn_csr_to_csr, LeidenParams};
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
    #[arg(long, default_value = "flat", help = "Cluster mode: flat | hierarchical | sweep")]
    mode: String,
    #[arg(long, default_value = "modularity", help = "Quality type: modularity | cpm")]
    quality: String,
    #[arg(long, default_value_t = 10, help = "Seeded Leiden runs (seed..seed+N-1); the highest-modularity labelling is kept")]
    restarts: usize,
    #[arg(long, default_value_t = 10, help = "Minimum cluster size (0 = disable)")]
    min_cluster_size: usize,
    #[arg(long, default_value_t = 0.2, help = "Min resolution for sweep mode")]
    resolution_min: f64,
    #[arg(long, default_value_t = 2.0, help = "Max resolution for sweep mode")]
    resolution_max: f64,
    #[arg(long, default_value_t = 0.2, help = "Resolution step for sweep mode")]
    resolution_step: f64,
    #[arg(long, help = "Ignore edge weights (every stored edge counts 1), like Seurat's leidenalg path; default uses the weights, like scanpy")]
    unweighted: bool,
    #[arg(short = 'p', long, default_value_t = 4)]
    threads: usize,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scCluster: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;
    if a.restarts == 0 {
        bail!("--restarts must be >= 1");
    }
    let params = LeidenParams {
        resolution: a.resolution,
        quality: parse_quality_type(&a.quality)?,
        seed: a.seed,
        restarts: a.restarts,
        min_cluster_size: a.min_cluster_size,
    };

    // Accept the full obsp key or a bare name (neighbors|wnn) -> {name}_connectivities.
    let graph_key = if a.graph.ends_with("_connectivities") { a.graph.clone() } else { format!("{}_connectivities", a.graph) };
    if a.mode == "sweep" {
        if a.resolution_step <= 0.0 {
            bail!("--resolution-step must be > 0 (got {})", a.resolution_step);
        }
        if a.resolution_min > a.resolution_max {
            bail!("--resolution-min ({}) must be <= --resolution-max ({})", a.resolution_min, a.resolution_max);
        }
        let store = Zarr::open(&a.input).context("open zarr read")?;
        let ad: AnnData<Zarr> = AnnData::open(store).context("open AnnData")?;
        let conn_elem = ad.obsp().get(&graph_key).with_context(|| format!("obsp key '{}' not found", graph_key))?;
        let conn_data: ArrayData = conn_elem.lock().as_mut().context("connectivities missing")?.data().context("read connectivities data")?;
        let dyn_csr: anndata::data::DynCsrMatrix = conn_data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;
        let mut csr = dyn_csr_to_csr(dyn_csr)?;
        if a.unweighted {
            csr.values_mut().iter_mut().for_each(|v| *v = 1.0);
        }

        let sweep_results = resolution_sweep(&csr, a.resolution_min, a.resolution_max, a.resolution_step, &params);

        println!("resolution\tn_clusters\tmodularity");
        for (res, nc, mod_v) in sweep_results {
            println!("{res}\t{nc}\t{mod_v}");
        }
        return Ok(());
    }

    let store = Zarr::open_rw(&a.input).context("open zarr read/write")?;
    let ad: AnnData<Zarr> = AnnData::open(store).context("open AnnData")?;
    let n = ad.n_obs();

    let conn_elem = ad.obsp().get(&graph_key).with_context(|| format!("obsp key '{}' not found", graph_key))?;
    let conn_data: ArrayData = conn_elem.lock().as_mut().context("connectivities missing")?.data().context("read connectivities data")?;
    let dyn_csr: anndata::data::DynCsrMatrix = conn_data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let mut csr = dyn_csr_to_csr(dyn_csr)?;
    if a.unweighted {
        csr.values_mut().iter_mut().for_each(|v| *v = 1.0);
    }

    let (labels, hierarchy_json) = match a.mode.as_str() {
        "flat" => {
            let labs = leiden(&csr, &params);
            (labs, None)
        }
        "hierarchical" => {
            let (labs, tree) = leiden_hierarchical(&csr, &params);
            (labs, Some(tree))
        }
        other => bail!("unsupported mode '{other}' (use flat, hierarchical, or sweep)"),
    };

    let obs_df = {
        let mut guard = ad.get_obs().lock();
        let elem = guard.as_mut().context("obs missing")?;
        elem.data().context("read obs")?.clone()
    };

    let cluster_str: Vec<Option<String>> = labels.iter().map(|&l| if l == u32::MAX { None } else { Some(l.to_string()) }).collect();
    let mut obs_df = obs_df;
    let s: Series = Series::new(a.key_added.as_str().into(), cluster_str);
    obs_df.with_column(s.into_column()).context("add clusters")?;
    ad.set_obs(obs_df)?;

    if let Some(tree) = hierarchy_json {
        let uns = ad.uns();
        let tree_str = serde_json::to_string(&tree).context("serialize hierarchy json")?;
        uns.add("hierarchy", tree_str).context("add hierarchy to uns")?;
    }

    let n_clusters = labels.iter().filter(|&&l| l != u32::MAX).max().copied().map(|v| v + 1).unwrap_or(0);
    eprintln!("scCluster: computed {} Leiden clusters ({}) at resolution {} for {} cells", n_clusters, a.mode, a.resolution, n);
    drop(ad);
    celltools_graph::store::drop_consolidated(&a.input)?;
    Ok(())
}
