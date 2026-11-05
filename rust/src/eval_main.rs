//! scEval-rs: clustering quality. Mean silhouette of a cluster column in an embedding
//! (euclidean, like sklearn) and, optionally, ARI/NMI against a reference label column.
//! Writes a `metric<TAB>value<TAB>note` TSV to stdout or `--output`.

use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use polars::prelude::DataFrame;
use scdeeptools_graph::metrics::{ari, nmi, silhouette};
use std::collections::HashMap;
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "scEval", about = "Compute evaluation metrics (silhouette, ARI/NMI vs reference labels)")]
struct Args {
    #[arg(short, long, help = "AnnData Zarr store")]
    input: PathBuf,
    #[arg(long, default_value = "leiden", help = "obs column with cluster labels")]
    labels: String,
    #[arg(long, default_value = "X_pca", help = "obsm embedding for the silhouette")]
    use_rep: String,
    #[arg(long, help = "Use only the first N dims of the embedding")]
    n_dims: Option<usize>,
    #[arg(long, help = "obs column with reference labels (adds ARI and NMI)")]
    reference: Option<String>,
    #[arg(short, long, help = "Output TSV (default: stdout)")]
    output: Option<PathBuf>,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scEval: {e:#}");
        std::process::exit(1);
    }
}

/// Column as strings; `None` for missing/null values.
fn column_labels(df: &DataFrame, name: &str) -> Result<Vec<Option<String>>> {
    let s = df.column(name).with_context(|| format!("obs column '{name}' not found"))?;
    Ok((0..s.len())
        .map(|i| match s.get(i) {
            Ok(v) if !v.is_null() => Some(v.get_str().map(str::to_string).unwrap_or_else(|| v.to_string().trim_matches('"').to_string())),
            _ => None,
        })
        .collect())
}

/// Dense integer codes in order of first appearance.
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
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open_rw(&a.input).context("open zarr")?).context("open AnnData")?;
    let n = ad.n_obs();

    let obs: DataFrame = {
        let mut g = ad.get_obs().lock();
        g.as_mut().context("obs missing")?.data().context("read obs")?.clone()
    };
    let lab = column_labels(&obs, &a.labels)?;
    let reference = a.reference.as_deref().map(|r| column_labels(&obs, r)).transpose()?;

    let emb: ndarray::ArrayD<f64> = {
        let elem = ad.obsm().get(&a.use_rep).with_context(|| format!("obsm key '{}' not found", a.use_rep))?;
        let data: ArrayData = elem.lock().as_mut().context("obsm missing")?.data().context("read obsm")?;
        data.try_into().map_err(|e| anyhow::anyhow!("{e:?}"))?
    };
    let d = a.n_dims.unwrap_or(emb.shape()[1]).min(emb.shape()[1]);

    // Cells with a label and a finite embedding row.
    let keep: Vec<usize> = (0..n).filter(|&i| lab[i].is_some() && (0..d).all(|c| emb[[i, c]].is_finite())).collect();
    if keep.len() < 2 {
        bail!("fewer than 2 cells have both a '{}' label and a finite '{}' embedding", a.labels, a.use_rep);
    }
    let codes = encode(keep.iter().map(|&i| lab[i].as_ref().unwrap()));
    let n_clusters = codes.iter().max().map_or(0, |m| m + 1);
    if n_clusters < 2 {
        bail!("silhouette needs at least 2 clusters, found {n_clusters}");
    }
    let x: Vec<f32> = keep.iter().flat_map(|&i| (0..d).map(move |c| (i, c))).map(|(i, c)| emb[[i, c]] as f32).collect();
    let labels: Vec<u32> = codes.iter().map(|&c| c as u32).collect();
    let (sil, _) = silhouette(&x, keep.len(), d, &labels);

    let mut out: Box<dyn Write> = match &a.output {
        Some(p) => Box::new(std::fs::File::create(p).with_context(|| format!("create {}", p.display()))?),
        None => Box::new(std::io::stdout()),
    };
    writeln!(out, "metric\tvalue\tnote")?;
    writeln!(out, "n_cells\t{}\t{} of {} cells with label and finite embedding", keep.len(), a.labels, n)?;
    writeln!(out, "n_clusters\t{n_clusters}\t{}", a.labels)?;
    writeln!(out, "silhouette\t{sil:.4}\t{} first {d} dims", a.use_rep)?;

    if let (Some(refl), Some(rname)) = (reference, a.reference.as_deref()) {
        let both: Vec<usize> = keep.iter().copied().filter(|&i| refl[i].is_some()).collect();
        if both.len() < 2 {
            bail!("fewer than 2 cells carry a '{rname}' label");
        }
        let pred = encode(both.iter().map(|&i| lab[i].as_ref().unwrap()));
        let truth = encode(both.iter().map(|&i| refl[i].as_ref().unwrap()));
        writeln!(out, "ari\t{:.4}\tvs {rname}, {} cells", ari(&truth, &pred), both.len())?;
        writeln!(out, "nmi\t{:.4}\tvs {rname}, {} cells", nmi(&truth, &pred), both.len())?;
    }
    Ok(())
}
