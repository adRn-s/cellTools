//! scCluster-rs: Leiden clustering on connectivities graph.

use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use polars::prelude::{IntoColumn, NamedFrom, Series};
use celltools_graph::cluster::{leiden, leiden_hierarchical, resolution_sweep, parse_quality_type, dyn_csr_to_csr};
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
    #[arg(long, default_value = "modularity", help = "Quality type: modularity | rber | cpm | significance | surprise")]
    quality: String,
    #[arg(long, default_value_t = 10, help = "Minimum cluster size (0 = disable)")]
    min_cluster_size: usize,
    #[arg(long, default_value_t = 0.2, help = "Min resolution for sweep mode")]
    resolution_min: f64,
    #[arg(long, default_value_t = 2.0, help = "Max resolution for sweep mode")]
    resolution_max: f64,
    #[arg(long, default_value_t = 0.2, help = "Resolution step for sweep mode")]
    resolution_step: f64,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scCluster: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let quality_type = parse_quality_type(&a.quality)?;

    if a.mode == "sweep" {
        let store = Zarr::open(&a.input).context("open zarr read")?;
        let ad: AnnData<Zarr> = AnnData::open(store).context("open AnnData")?;
        let conn_elem = ad.obsp().get(&a.graph).with_context(|| format!("obsp key '{}' not found", a.graph))?;
        let conn_data: ArrayData = conn_elem.lock().as_mut().context("connectivities missing")?.data().context("read connectivities data")?;
        let dyn_csr: anndata::data::DynCsrMatrix = conn_data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;
        let csr = dyn_csr_to_csr(dyn_csr)?;

        let sweep_results = resolution_sweep(
            &csr,
            a.resolution_min,
            a.resolution_max,
            a.resolution_step,
            a.seed,
            a.min_cluster_size,
            quality_type,
        );

        println!("resolution\tn_clusters\tmodularity");
        for (res, nc, mod_v) in sweep_results {
            println!("{res}\t{nc}\t{mod_v}");
        }
        return Ok(());
    }

    let store = Zarr::open_rw(&a.input).context("open zarr read/write")?;
    let ad: AnnData<Zarr> = AnnData::open(store).context("open AnnData")?;
    let n = ad.n_obs();

    let conn_elem = ad.obsp().get(&a.graph).with_context(|| format!("obsp key '{}' not found", a.graph))?;
    let conn_data: ArrayData = conn_elem.lock().as_mut().context("connectivities missing")?.data().context("read connectivities data")?;
    let dyn_csr: anndata::data::DynCsrMatrix = conn_data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let csr = dyn_csr_to_csr(dyn_csr)?;

    let (labels, hierarchy_json) = match a.mode.as_str() {
        "flat" => {
            let labs = leiden(&csr, a.resolution, -1, a.seed, a.min_cluster_size, quality_type);
            (labs, None)
        }
        "hierarchical" => {
            let (labs, tree) = leiden_hierarchical(&csr, a.resolution, -1, a.seed, a.min_cluster_size, quality_type);
            (labs, Some(tree))
        }
        other => bail!("unsupported mode '{other}' (use flat, hierarchical, or sweep)"),
    };

    let obs_df = {
        let mut guard = ad.get_obs().lock();
        let elem = guard.as_mut().context("obs missing")?;
        elem.data().context("read obs")?.clone()
    };

    let cluster_str: Vec<String> = labels.iter().map(|&l| if l == u32::MAX { "-1".to_string() } else { l.to_string() }).collect();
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
    Ok(())
}
