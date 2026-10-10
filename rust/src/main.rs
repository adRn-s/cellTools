//! scCountMatrix: fragments.tsv.gz -> cells x features AnnData (Zarr). See docs/SPEC.md.
//!
//! Feature set, exactly one of: `--bins N` (fixed tiles, default 500), `--peaks FILE` (BED3+),
//! `--tss FILE` (GTF gene TSS windows, `--flank N`). All three share one counting and CSR path.

mod count;
mod features;

use anndata::{AnnData, AnnDataOp, ArrayData, ElemCollectionOp};
use anndata::data::{DataFrameIndex, DynCsrMatrix};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::{ArgGroup, Parser};
use count::{count_features, count_tiles, n_tiles, ContigCounts, Params};
use features::FeatureSet;
use nalgebra_sparse::csr::CsrMatrix;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "scCountMatrix",
    version,
    about = "Count Tn5 insertions per cell and feature (tiles, peaks or TSS windows) into AnnData (Zarr)",
    group(ArgGroup::new("feature_set").args(["bins", "peaks", "tss"]))
)]
struct Args {
    /// bgzip + tabix fragments file (barcode in column 4)
    #[arg(short, long)]
    input: PathBuf,
    /// Output AnnData Zarr store (replaced if it exists)
    #[arg(short, long)]
    output: PathBuf,
    /// Two columns, name<TAB>length. Defines the contigs (and their order) that become columns
    #[arg(long)]
    chrom_sizes: PathBuf,
    /// Barcode whitelist, one per line (first column used). Defines rows. Default: all barcodes seen
    #[arg(long)]
    barcodes: Option<PathBuf>,
    /// Feature set: fixed tiles of N bp (ArchR default 500 when no feature set is given)
    #[arg(long)]
    bins: Option<u64>,
    /// Feature set: peaks, BED3+ (0-based half-open). Columns = peaks in file order
    #[arg(long)]
    peaks: Option<PathBuf>,
    /// Feature set: TSS windows from a GTF (.gz ok). Columns = `gene` records in GTF order
    #[arg(long)]
    tss: Option<PathBuf>,
    /// TSS window half-width in bp, window = [TSS - N, TSS + N] (default 2000). Only with --tss
    #[arg(long, requires = "tss")]
    flank: Option<u64>,
    /// Contigs to skip, comma separated; pass "" to skip none (ArchR default chrM,chrY)
    #[arg(long, value_delimiter = ',', default_value = "chrM,chrY")]
    exclude_chr: Vec<String>,
    /// Minimum fragment size (ArchR default 10)
    #[arg(long, default_value_t = 10)]
    min_frag_size: u64,
    /// Maximum fragment size (ArchR default 2000)
    #[arg(long, default_value_t = 2000)]
    max_frag_size: u64,
    /// Store 0/1 instead of insertion counts (ArchR behaviour; default is raw counts)
    #[arg(long)]
    binarize: bool,
    /// Threads
    #[arg(short = 'p', long, default_value_t = 1)]
    threads: usize,
}

/// The resolved feature set, with features loaded for peaks and TSS.
enum Kind {
    Tiles(u64),
    Peaks(FeatureSet, PathBuf),
    Tss(FeatureSet, PathBuf, u64),
}

fn read_chrom_sizes(path: &PathBuf, exclude: &HashSet<&str>) -> Result<Vec<(String, u64)>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
    let mut out = Vec::new();
    for line in text.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
        let mut f = line.split('\t');
        let (Some(n), Some(l)) = (f.next(), f.next()) else { bail!("bad chrom-sizes line: {line}") };
        let len: u64 = l.trim().parse().with_context(|| format!("bad length in: {line}"))?;
        if !exclude.contains(n) {
            out.push((n.to_string(), len));
        }
    }
    if out.is_empty() {
        bail!("no contigs left after --exclude-chr");
    }
    Ok(out)
}

fn read_barcodes(path: &PathBuf) -> Result<Vec<String>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for line in text.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
        let bc = line.split('\t').next().unwrap().to_string();
        if !seen.insert(bc.clone()) {
            bail!("duplicate barcode in whitelist: {bc}");
        }
        out.push(bc);
    }
    Ok(out)
}

fn main() -> Result<()> {
    let a = Args::parse();
    if a.min_frag_size > a.max_frag_size {
        bail!("need --min-frag-size <= --max-frag-size");
    }
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;

    let exclude: HashSet<&str> = a.exclude_chr.iter().map(String::as_str).collect();
    let contigs = read_chrom_sizes(&a.chrom_sizes, &exclude)?;

    // clap's ArgGroup guarantees at most one of --bins/--peaks/--tss
    let kind = match (a.bins, &a.peaks, &a.tss) {
        (None, None, None) | (Some(_), None, None) => {
            let bins = a.bins.unwrap_or(500);
            if bins == 0 {
                bail!("need --bins > 0");
            }
            Kind::Tiles(bins)
        }
        (None, Some(p), None) => Kind::Peaks(features::read_peaks(p, &contigs)?, p.clone()),
        (None, None, Some(g)) => {
            let flank = a.flank.unwrap_or(2000);
            Kind::Tss(features::read_tss(g, &contigs, flank)?, g.clone(), flank)
        }
        _ => bail!("only one of --bins, --peaks, --tss may be given"),
    };
    if let Kind::Tss(_, _, f) = &kind {
        if *f > u32::MAX as u64 {
            bail!("--flank must fit in 32 bits");
        }
    }

    let mut tbi = a.input.clone().into_os_string();
    tbi.push(".tbi");
    let index = noodles_tabix::fs::read(&tbi).with_context(|| format!("read {}", PathBuf::from(&tbi).display()))?;
    let in_index: HashSet<String> = {
        use noodles_csi::BinningIndex;
        let h = index.header().context("tabix index has no header")?;
        h.reference_sequence_names().iter().map(|n| n.to_string()).collect()
    };

    let whitelist_names = a.barcodes.as_ref().map(read_barcodes).transpose()?;
    let whitelist: Option<HashMap<String, u32>> = whitelist_names
        .as_ref()
        .map(|v| v.iter().enumerate().map(|(i, b)| (b.clone(), i as u32)).collect());

    let p = Params { min_frag: a.min_frag_size, max_frag: a.max_frag_size };
    let results = contigs
        .par_iter()
        .enumerate()
        .map(|(i, (name, len))| {
            if !in_index.contains(name) {
                return Ok(ContigCounts { names: vec![], entries: vec![] });
            }
            match &kind {
                Kind::Tiles(tile) => {
                    count_tiles(&a.input, &index, name, *len, *tile, &p, whitelist.as_ref())
                }
                Kind::Peaks(fs, _) | Kind::Tss(fs, _, _) => {
                    count_features(&a.input, &index, name, *len, &p, whitelist.as_ref(), &fs.per_contig[i])
                }
            }
        })
        .collect::<Result<Vec<_>>>()?;
    let missing = contigs.iter().filter(|(n, _)| !in_index.contains(n)).count();
    if missing > 0 {
        eprintln!("note: {missing} contigs from --chrom-sizes not in the tabix index (counted as empty)");
    }

    // rows
    let mut row_names: Vec<String> = whitelist_names.clone().unwrap_or_default();
    let mut global: HashMap<String, u32> = HashMap::new();
    let mut per_contig: Vec<Vec<(u32, u32, u32)>> = Vec::with_capacity(results.len());
    for r in results {
        if whitelist.is_some() {
            per_contig.push(r.entries);
            continue;
        }
        let remap: Vec<u32> = r
            .names
            .iter()
            .map(|n| {
                *global.entry(n.clone()).or_insert_with(|| {
                    row_names.push(n.clone());
                    (row_names.len() - 1) as u32
                })
            })
            .collect();
        per_contig.push(r.entries.into_iter().map(|(c, t, n)| (remap[c as usize], t, n)).collect());
    }

    // columns: tiles per contig (contigs in --chrom-sizes order); features are already global
    let (var_names, offsets): (Vec<String>, Vec<usize>) = match &kind {
        Kind::Tiles(bins) => {
            let mut offsets = Vec::with_capacity(contigs.len());
            let mut ncols: u64 = 0;
            let mut var_names: Vec<String> = Vec::new();
            for (name, len) in &contigs {
                offsets.push(ncols as usize);
                let nt = n_tiles(*len, *bins);
                for k in 0..nt {
                    // tile k holds 1-based positions [k*bins, k*bins + bins - 1] (ArchR: trunc(pos / tileSize))
                    var_names.push(format!("{name}:{}-{}", k * bins, ((k + 1) * bins - 1).min(*len)));
                }
                ncols += nt;
            }
            (var_names, offsets)
        }
        Kind::Peaks(fs, _) | Kind::Tss(fs, _, _) => (fs.names.clone(), vec![0; contigs.len()]),
    };
    let ncols = var_names.len();

    // CSR. Tiles: per-contig entries are sorted and contigs ascend, so rows come out sorted.
    // Features: columns are not contig-ordered, so each row is sorted below.
    let nrows = row_names.len();
    let mut indptr = vec![0usize; nrows + 1];
    for e in &per_contig {
        for &(c, _, _) in e {
            indptr[c as usize + 1] += 1;
        }
    }
    for i in 0..nrows {
        indptr[i + 1] += indptr[i];
    }
    let nnz = indptr[nrows];
    let mut cursor = indptr.clone();
    let mut indices = vec![0usize; nnz];
    let mut data = vec![0u32; nnz];
    for (e, off) in per_contig.iter().zip(&offsets) {
        for &(c, t, n) in e {
            let i = cursor[c as usize];
            cursor[c as usize] += 1;
            indices[i] = off + t as usize;
            data[i] = if a.binarize { 1 } else { n };
        }
    }
    for r in 0..nrows {
        let range = indptr[r]..indptr[r + 1];
        if indices[range.clone()].windows(2).all(|w| w[0] < w[1]) {
            continue;
        }
        let mut pairs: Vec<(usize, u32)> = indices[range.clone()]
            .iter()
            .copied()
            .zip(data[range.clone()].iter().copied())
            .collect();
        pairs.sort_unstable_by_key(|p| p.0);
        for (k, (ix, d)) in pairs.into_iter().enumerate() {
            indices[range.start + k] = ix;
            data[range.start + k] = d;
        }
    }
    eprintln!("{nrows} cells x {ncols} features, {nnz} non-zero");

    let x = CsrMatrix::try_from_csr_data(nrows, ncols, indptr, indices, data)
        .map_err(|e| anyhow::anyhow!("invalid CSR: {e}"))?;
    let _ = std::fs::remove_dir_all(&a.output);
    let adata: AnnData<Zarr> = AnnData::new(&a.output)?;
    adata.set_x(ArrayData::from(DynCsrMatrix::from(x)))?;
    adata.set_obs_names(DataFrameIndex::from(row_names))?;
    adata.set_var_names(DataFrameIndex::from(var_names))?;
    let uns = adata.uns();
    uns.add("tool", env!("CARGO_PKG_NAME").to_string())?;
    uns.add("tool_version", env!("CARGO_PKG_VERSION").to_string())?;
    uns.add("binarized", a.binarize)?;
    uns.add("source", a.input.display().to_string())?;
    match &kind {
        Kind::Tiles(bins) => {
            uns.add("feature_set", "tiles".to_string())?;
            uns.add("tile_size", *bins as u32)?;
        }
        Kind::Peaks(_, file) => {
            uns.add("feature_set", "peaks".to_string())?;
            uns.add("features_file", file.display().to_string())?;
        }
        Kind::Tss(_, file, flank) => {
            uns.add("feature_set", "tss".to_string())?;
            uns.add("features_file", file.display().to_string())?;
            uns.add("flank", *flank as u32)?;
        }
    }
    adata.close()?;
    Ok(())
}
