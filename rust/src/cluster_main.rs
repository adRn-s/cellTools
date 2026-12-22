//! cellCluster-rs: Leiden clustering on connectivities graph.

use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use polars::prelude::{IntoColumn, NamedFrom, Series};
use celltools_graph::cluster::{auto_resolution, leiden, leiden_hierarchical, resolution_grid, resolution_sweep, parse_quality_type, dyn_csr_to_csr, LeidenParams};
use celltools_graph::decisions::Decisions;
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use serde_json::json;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "cellCluster", about = "Leiden clustering on AnnData connectivities graph")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store (modified in place)")]
    input: PathBuf,
    #[arg(long, default_value = "neighbors_connectivities", help = "obsp key of the graph to cluster")]
    graph: String,
    #[arg(long, default_value = "leiden", help = "obs column to write")]
    key_added: String,
    #[arg(long, default_value = "1.0", help = "Leiden resolution (a number), or auto: pick it label-free from the --resolution-min/max/step grid by seed stability (see --auto-seeds, --auto-min-ari); flat and hierarchical modes")]
    resolution: String,
    #[arg(long, env = "CELLTOOLS_SEED_SWEEPS", default_value_t = 5, help = "--resolution auto: seeded single Leiden runs per grid resolution (sub-seeds mix(seed, 0..N-1), at least 2; default from env CELLTOOLS_SEED_SWEEPS)")]
    auto_seeds: usize,
    #[arg(long, default_value_t = 0.9, help = "--resolution auto: a resolution is stable when the mean pairwise ARI of its seeded runs is at least this; the finest stable one (before the first drop) is chosen")]
    auto_min_ari: f64,
    #[arg(long, env = "CELLTOOLS_SEED_SWEEPS", default_value_t = 1, help = "--mode sweep: seeded single Leiden runs per resolution (sub-seeds mix(seed, 0..N-1)); 1 = one run as before, N >= 2 also reports the seed-to-seed pairwise ARI (N times the time); default from env CELLTOOLS_SEED_SWEEPS")]
    sweep_seeds: usize,
    #[arg(long, env = "CELLTOOLS_SEED", default_value = "0", value_parser = celltools_graph::seed::parse)]
    seed: u64,
    #[arg(long, default_value = "flat", help = "Cluster mode: flat | hierarchical | sweep")]
    mode: String,
    #[arg(long, default_value = "modularity", help = "Quality type: modularity | cpm")]
    quality: String,
    #[arg(long, default_value_t = 10, help = "Seeded Leiden runs (sub-seeds mix(seed, 0..N-1)); the highest-modularity labelling is kept")]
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
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellCluster: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellCluster", a.verbose.count);
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;
    if a.restarts == 0 {
        bail!("--restarts must be >= 1");
    }
    let auto = a.resolution.eq_ignore_ascii_case("auto");
    let mut resolution: f64 = if auto { 1.0 } else { a.resolution.parse().with_context(|| format!("--resolution must be a number or 'auto' (got '{}')", a.resolution))? };
    if auto && a.mode == "sweep" {
        bail!("--resolution auto does not combine with --mode sweep (the sweep already lists every resolution)");
    }
    check_seed_counts(&a, auto)?;
    if auto {
        if a.resolution_step <= 0.0 || a.resolution_min > a.resolution_max {
            bail!("--resolution auto needs --resolution-min <= --resolution-max and --resolution-step > 0");
        }
    }
    let mut params = LeidenParams {
        resolution,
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

        let mut dec = Decisions::new("cellCluster", "cluster");
        dec.diagnostic("seed", a.seed);
        dec.count("cells", ad.n_obs());
        let mut criterion = Vec::new();
        if a.sweep_seeds >= 2 {
            let grid = resolution_grid(a.resolution_min, a.resolution_max, a.resolution_step);
            let t0 = std::time::Instant::now();
            println!("resolution\tn_clusters\tn_clusters_sd\tmean_pairwise_ari\tmin_pairwise_ari\tmodularity");
            for (i, &res) in grid.iter().enumerate() {
                let (rows, _) = auto_resolution(&csr, &[res], a.sweep_seeds, 1.0, &params)?;
                let r = &rows[0];
                println!("{}\t{:.1}\t{:.2}\t{:.4}\t{:.4}\t{:.4}", r.resolution, r.n_clusters_mean, r.n_clusters_sd, r.ari_mean, r.ari_min, r.modularity);
                let el = t0.elapsed().as_secs_f64();
                let left = el / (i + 1) as f64 * (grid.len() - i - 1) as f64;
                eprintln!("cellCluster: sweep resolution {} done ({}/{}, {} seeds each, {:.1} s elapsed, about {:.0} s left)", r.resolution, i + 1, grid.len(), a.sweep_seeds, el, left);
                criterion.push(json!({"resolution": r.resolution, "clusters": r.n_clusters_mean, "clusters_sd": r.n_clusters_sd, "mean_pairwise_ari": r.ari_mean, "min_pairwise_ari": r.ari_min, "modularity": r.modularity}));
            }
        } else {
            let sweep_results = resolution_sweep(&csr, a.resolution_min, a.resolution_max, a.resolution_step, &params);
            println!("resolution\tn_clusters\tmodularity");
            for (res, nc, mod_v) in sweep_results {
                println!("{res}\t{nc}\t{mod_v}");
                criterion.push(json!({"resolution": res, "clusters": nc, "mean_pairwise_ari": null, "modularity": mod_v}));
            }
        }
        dec.diagnostic("mode", "sweep");
        v.lap("sweep");
        dec.diagnostic("criterion", criterion);
        dec.write(&a.input)?;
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
    v.medium(format_args!("graph '{graph_key}': {} cells, {} edges, mode {}, quality {}, resolution {}, restarts {}, min cluster size {}", csr.nrows(), csr.nnz(), a.mode, a.quality, a.resolution, a.restarts, a.min_cluster_size));
    v.medium(format_args!("seed = {}", a.seed));
    v.lap("load graph");

    let mut dec = Decisions::new("cellCluster", "cluster");
    dec.diagnostic("seed", a.seed);
    if auto {
        let t0 = std::time::Instant::now();
        let grid = resolution_grid(a.resolution_min, a.resolution_max, a.resolution_step);
        let (rows, pick) = auto_resolution(&csr, &grid, a.auto_seeds, a.auto_min_ari, &params)?;
        eprintln!("cellCluster: --resolution auto: {} seeds per resolution, stable = mean pairwise ARI >= {}", a.auto_seeds, a.auto_min_ari);
        eprintln!("resolution\tn_clusters_mean\tn_clusters_sd\tari_mean\tari_min\tmodularity\tchosen");
        for (i, r) in rows.iter().enumerate() {
            eprintln!("{}\t{:.1}\t{:.2}\t{:.4}\t{:.4}\t{:.4}\t{}", r.resolution, r.n_clusters_mean, r.n_clusters_sd, r.ari_mean, r.ari_min, r.modularity, if i == pick { "*" } else { "" });
        }
        resolution = rows[pick].resolution;
        params.resolution = resolution;
        if rows[0].ari_mean < a.auto_min_ari {
            eprintln!("cellCluster: NOTE --resolution auto: no grid resolution reaches ARI {}; took the most stable one", a.auto_min_ari);
        } else if pick + 1 == rows.len() {
            eprintln!("cellCluster: NOTE --resolution auto: the whole grid is stable; the choice sits on the upper edge, raise --resolution-max");
        }
        eprintln!("cellCluster: --resolution auto chose {} ({:.1} s)", resolution, t0.elapsed().as_secs_f64());
        v.lap("resolution auto");
        dec.resolve(
            "resolution",
            resolution,
            &format!("finest grid resolution whose {} seeded runs agree (mean pairwise ARI >= {}); the most stable one when none does", a.auto_seeds, a.auto_min_ari),
        );
        dec.diagnostic(
            "criterion",
            rows.iter()
                .enumerate()
                .map(|(i, r)| json!({"resolution": r.resolution, "clusters": r.n_clusters_mean, "clusters_sd": r.n_clusters_sd, "mean_pairwise_ari": r.ari_mean, "min_pairwise_ari": r.ari_min, "modularity": r.modularity, "chosen": i == pick}))
                .collect::<Vec<_>>(),
        );
        if rows[0].ari_mean < a.auto_min_ari {
            dec.warn(format!("no grid resolution reaches mean pairwise ARI {}; took the most stable one ({})", a.auto_min_ari, resolution));
        } else if pick + 1 == rows.len() {
            dec.warn(format!("the whole grid is stable; the chosen resolution {} sits on the upper edge, raise --resolution-max", resolution));
        }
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
    v.lap("clustering");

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
    eprintln!("cellCluster: computed {} Leiden clusters ({}) at resolution {} for {} cells", n_clusters, a.mode, resolution, n);
    v.medium(format_args!("{} cells unlabelled (below min cluster size {})", labels.iter().filter(|&&l| l == u32::MAX).count(), a.min_cluster_size));
    if v.enabled(Level::High) {
        let mut sizes = vec![0usize; n_clusters as usize];
        for &l in labels.iter().filter(|&&l| l != u32::MAX) {
            sizes[l as usize] += 1;
        }
        v.high(format_args!("cluster sizes: min {}, max {}", sizes.iter().min().copied().unwrap_or(0), sizes.iter().max().copied().unwrap_or(0)));
    }
    dec.count("cells", n);
    dec.count("clusters", n_clusters);
    dec.diagnostic("modularity", celltools_graph::metrics::modularity(&csr, &labels));
    dec.diagnostic("resolution", resolution);
    dec.diagnostic("mode", a.mode.as_str());
    drop(ad);
    celltools_graph::store::drop_consolidated(&a.input)?;
    dec.write(&a.input)?;
    Ok(())
}

/// The seed counts of the diagnostic modes. Only the mode that reads a count checks it, so
/// a CELLTOOLS_SEED_SWEEPS value never fails a flat or hierarchical run.
fn check_seed_counts(a: &Args, auto: bool) -> Result<()> {
    if a.mode == "sweep" && a.sweep_seeds == 0 {
        bail!("--sweep-seeds must be >= 1 (set it, or CELLTOOLS_SEED_SWEEPS)");
    }
    if auto && a.auto_seeds < 2 {
        bail!("--auto-seeds must be >= 2 (set it, or CELLTOOLS_SEED_SWEEPS)");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(extra: &[&str]) -> std::result::Result<Args, clap::Error> {
        let mut argv = vec!["cellCluster", "-i", "x.zarr"];
        argv.extend_from_slice(extra);
        Args::try_parse_from(argv)
    }

    // One test: the environment is process-wide, so the cases run in sequence.
    #[test]
    fn cluster_seed_sweeps_env_defaults() {
        std::env::remove_var("CELLTOOLS_SEED_SWEEPS");
        let a = parse(&[]).unwrap();
        assert_eq!((a.sweep_seeds, a.auto_seeds), (1, 5));

        std::env::set_var("CELLTOOLS_SEED_SWEEPS", "3");
        let a = parse(&[]).unwrap();
        assert_eq!((a.sweep_seeds, a.auto_seeds), (3, 3));
        let a = parse(&["--sweep-seeds", "7"]).unwrap();
        assert_eq!((a.sweep_seeds, a.auto_seeds), (7, 3));

        std::env::set_var("CELLTOOLS_SEED_SWEEPS", "abc");
        assert!(parse(&[]).is_err());
        std::env::set_var("CELLTOOLS_SEED_SWEEPS", "-1");
        assert!(parse(&[]).is_err());

        std::env::set_var("CELLTOOLS_SEED_SWEEPS", "0");
        let a = parse(&["--mode", "sweep"]).unwrap();
        let err = check_seed_counts(&a, false).unwrap_err().to_string();
        assert!(err.contains("--sweep-seeds must be >= 1"), "{err}");
        let a = parse(&[]).unwrap();
        assert!(check_seed_counts(&a, false).is_ok(), "flat run must ignore the env");

        std::env::set_var("CELLTOOLS_SEED_SWEEPS", "1");
        let a = parse(&["--resolution", "auto"]).unwrap();
        let err = check_seed_counts(&a, true).unwrap_err().to_string();
        assert!(err.contains("--auto-seeds must be >= 2"), "{err}");
        let a = parse(&["--resolution", "auto", "--auto-seeds", "4"]).unwrap();
        assert!(check_seed_counts(&a, true).is_ok());

        std::env::remove_var("CELLTOOLS_SEED_SWEEPS");
    }
}
