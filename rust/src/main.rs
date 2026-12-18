//! cellCountMatrix-atac: fragments.tsv.gz -> cells x features AnnData (Zarr). See SPEC.md in the internal docs repo.
//!
//! Feature set, exactly one of: `--bins N` (fixed tiles, default 500), `--peaks FILE` (BED3+),
//! `--tss FILE` (GTF gene TSS windows, `--flank N`). All three share one counting and CSR path.

mod count;
mod features;
#[cfg(test)]
mod test_util;

use anndata::{AnnData, AnnDataOp, ArrayData, ElemCollectionOp};
use anndata::data::{DataFrameIndex, DynCsrMatrix};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::{ArgGroup, Parser};
use count::{count_features, count_tiles, n_tiles, ContigCounts, Params};
use features::FeatureSet;
use nalgebra_sparse::csr::CsrMatrix;
use rayon::prelude::*;
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use std::collections::{HashMap, HashSet};
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "cellCountMatrix-atac",
    version,
    about = "Count Tn5 insertions per cell and feature (tiles, peaks or TSS windows) into AnnData (Zarr)",
    group(ArgGroup::new("feature_set").args(["bins", "peaks", "tss"]))
)]
struct Args {
    /// Fragments file (bgzip + tabix, barcode in column 4) or, if the name ends in .bam, a coordinate-sorted indexed BAM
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
    /// Feature set: TSS windows from a GTF (.gz ok; see --tss-feature) or BED (chrom, 0-based pos, [strand], [name], chosen by `.bed` extension). Columns = records in file order
    #[arg(long)]
    tss: Option<PathBuf>,
    /// TSS window half-width in bp, window = [TSS - N, TSS + N] (default 2000). Only with --tss
    #[arg(long, requires = "tss")]
    flank: Option<u64>,
    /// TSS record type when --tss is a GTF (ignored for BED). cellQC defaults to transcript
    #[arg(long, default_value = "gene", value_parser = ["gene", "transcript"])]
    tss_feature: String,
    /// Keep only these contigs of --chrom-sizes, comma separated (applied after --exclude-chr)
    #[arg(long, value_delimiter = ',')]
    contigs: Option<Vec<String>>,
    /// Contigs to skip, comma separated; pass "" to skip none. Default chrM,chrY (ArchR); chrM,chrY,M,Y with --standard snapatac2
    #[arg(long, value_delimiter = ',')]
    exclude_chr: Option<Vec<String>>,
    /// Minimum fragment size. Default 10 (ArchR); 0 with --standard snapatac2
    #[arg(long)]
    min_frag_size: Option<u64>,
    /// Maximum fragment size. Default 2000 (ArchR); none with --standard snapatac2
    #[arg(long)]
    max_frag_size: Option<u64>,
    /// Counting rules: snapatac2 (default; `add_tile_matrix`/`make_peak_matrix`/`make_fragment_file`, paired-insertion:
    /// 0-based tile index, a fragment counts once per tile or feature that holds both its ends), archr (tiles
    /// `trunc(pos/N)`, one count per Tn5 insertion) or cellranger (peaks only; one count per Tn5 insertion, so a
    /// fragment inside a peak counts twice, as Cell Ranger ARC does). Sets the defaults of --exclude-chr,
    /// --min-frag-size, --max-frag-size and --min-mapq
    #[arg(long, default_value = "snapatac2", value_parser = ["archr", "snapatac2", "cellranger"])]
    standard: String,
    /// BAM input only: barcode tag (10x: CB). ArchR uses the read name instead; we use a tag
    #[arg(long, default_value = "CB")]
    bam_tag: String,
    /// BAM input only: Tn5 offset added to the 1-based leftmost position (ArchR offsetPlus)
    #[arg(long, default_value_t = 4, allow_negative_numbers = true)]
    offset_plus: i64,
    /// BAM input only: Tn5 offset added to the fragment end (ArchR offsetMinus)
    #[arg(long, default_value_t = -5, allow_negative_numbers = true)]
    offset_minus: i64,
    /// BAM input only: skip records with MAPQ below this (snapatac2: both mates, default 30; archr: none)
    #[arg(long)]
    min_mapq: Option<u8>,
    /// BAM input only: skip records flagged duplicate (0x400) (archr only; snapatac2 always skips them)
    #[arg(long)]
    drop_duplicates: bool,
    /// Store 0/1 instead of insertion counts (ArchR behaviour; default is raw counts)
    #[arg(long)]
    binarize: bool,
    /// Threads
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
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
    let v = Verbosity::new("cellCountMatrix-atac", a.verbose.count);
    if v.enabled(Level::High) {
        v.high(format_args!("input {}: {} bytes", a.input.display(), std::fs::metadata(&a.input)?.len()));
    }
    let snap = a.standard == "snapatac2";
    let cellranger = a.standard == "cellranger";
    // Defaults shared by snapatac2 and cellranger: no fragment-size window, chrM/chrY and their aliases excluded
    let wide = a.standard != "archr";
    let min_frag = a.min_frag_size.unwrap_or(if wide { 0 } else { 10 });
    let max_frag = a.max_frag_size.unwrap_or(if wide { i64::MAX as u64 } else { 2000 });
    if min_frag > max_frag {
        bail!("need --min-frag-size <= --max-frag-size");
    }
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;

    let exclude_list: Vec<String> = a.exclude_chr.clone().unwrap_or_else(|| {
        let d: &[&str] = if wide { &["chrM", "chrY", "M", "Y"] } else { &["chrM", "chrY"] };
        d.iter().map(|s| s.to_string()).collect()
    });
    let exclude: HashSet<&str> = exclude_list.iter().map(String::as_str).collect();
    let mut contigs = read_chrom_sizes(&a.chrom_sizes, &exclude)?;
    if let Some(allowed) = &a.contigs {
        let allowed_set: HashSet<&str> = allowed.iter().map(String::as_str).collect();
        contigs.retain(|(n, _)| allowed_set.contains(n.as_str()));
        if contigs.is_empty() {
            bail!("--contigs filter removed all contigs");
        }
    }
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
            Kind::Tss(features::read_tss_auto(g, &contigs, flank, &a.tss_feature)?, g.clone(), flank)
        }
        _ => bail!("only one of --bins, --peaks, --tss may be given"),
    };
    match &kind {
        Kind::Tiles(bins) => v.medium(format_args!("tiles of {bins} bp")),
        Kind::Peaks(fs, _) | Kind::Tss(fs, _, _) => v.medium(format_args!("{} features", fs.names.len())),
    }
    v.lap("read features");
    if cellranger && !matches!(kind, Kind::Peaks(..)) {
        bail!("--standard cellranger only applies to --peaks");
    }
    if let Kind::Tss(_, _, f) = &kind {
        if *f > u32::MAX as u64 {
            bail!("--flank must fit in 32 bits");
        }
    }

    let is_bam = a.input.extension().is_some_and(|e| e == "bam");
    if !is_bam && (a.bam_tag != "CB" || a.offset_plus != 4 || a.offset_minus != -5 || a.min_mapq.is_some() || a.drop_duplicates) {
        bail!("--bam-tag/--offset-plus/--offset-minus/--min-mapq/--drop-duplicates only apply to BAM input (-i *.bam)");
    }
    if a.bam_tag.len() != 2 {
        bail!("--bam-tag must be a 2-character SAM tag, got {:?}", a.bam_tag);
    }
    let in_index: HashSet<String> = if is_bam {
        use rust_htslib::bam::Read;
        let r = rust_htslib::bam::IndexedReader::from_path(&a.input)
            .with_context(|| format!("open {} (and its .bai)", a.input.display()))?;
        r.header().target_names().into_iter().map(|n| String::from_utf8_lossy(n).into_owned()).collect()
    } else {
        let r = rust_htslib::tbx::Reader::from_path(&a.input)
            .with_context(|| format!("open {} (and its .tbi)", a.input.display()))?;
        r.seqnames().into_iter().collect()
    };

    let whitelist_names = a.barcodes.as_ref().map(read_barcodes).transpose()?;
    let whitelist: Option<HashMap<String, u32>> = whitelist_names
        .as_ref()
        .map(|v| v.iter().enumerate().map(|(i, b)| (b.clone(), i as u32)).collect());
    if let Some(w) = &whitelist_names {
        v.medium(format_args!("whitelist: {} barcodes", w.len()));
    }

    let min_mapq = a.min_mapq.unwrap_or(if wide { 30 } else { 0 });
    v.medium(format_args!("standard {}: {} contigs, fragment size {min_frag}-{max_frag}, min MAPQ {min_mapq}", a.standard, contigs.len()));
    let p = Params {
        min_frag,
        max_frag,
        bam: is_bam,
        bam_tag: a.bam_tag.clone().into_bytes(),
        offset_plus: a.offset_plus,
        offset_minus: a.offset_minus,
        min_mapq,
        drop_dup: a.drop_duplicates,
        snap,
    };
    let results = contigs
        .par_iter()
        .enumerate()
        .map(|(i, (name, len))| {
            if !in_index.contains(name) {
                return Ok(ContigCounts { names: vec![], entries: vec![] });
            }
            match &kind {
                Kind::Tiles(tile) => {
                    count_tiles(&a.input, name, *len, *tile, &p, whitelist.as_ref())
                }
                Kind::Peaks(fs, _) | Kind::Tss(fs, _, _) => {
                    count_features(&a.input, name, *len, &p, whitelist.as_ref(), &fs.per_contig[i])
                }
            }
        })
        .collect::<Result<Vec<_>>>()?;
    v.lap("count");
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
    let (ncols, offsets): (usize, Vec<usize>) = match &kind {
        Kind::Tiles(bins) => {
            let mut offsets = Vec::with_capacity(contigs.len());
            let mut n = 0usize;
            for (_, len) in &contigs {
                offsets.push(n);
                n += n_tiles(*len, *bins, snap) as usize;
            }
            (n, offsets)
        }
        Kind::Peaks(fs, _) | Kind::Tss(fs, _, _) => (fs.names.len(), vec![0; contigs.len()]),
    };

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
    drop(per_contig);
    eprintln!("{nrows} cells x {ncols} features, {nnz} non-zero");
    v.lap("build CSR");

    let x = CsrMatrix::try_from_csr_data(nrows, ncols, indptr, indices, data)
        .map_err(|e| anyhow::anyhow!("invalid CSR: {e}"))?;
    celltools_graph::store::prepare_output(&a.output)?;
    let adata: AnnData<Zarr> = AnnData::new(&a.output)?;
    adata.set_x(ArrayData::from(DynCsrMatrix::from(x)))?;
    adata.set_obs_names(DataFrameIndex::from(row_names))?;
    // var_names are built last: 6M Strings (~0.4 GB) must not coexist with the set_x conversion peak
    let var_names: Vec<String> = match &kind {
        Kind::Tiles(bins) => {
            let mut names = Vec::with_capacity(ncols);
            for (name, len) in &contigs {
                for k in 0..n_tiles(*len, *bins, snap) {
                    names.push(format!("{}:{}-{}", name, k * bins, ((k + 1) * bins - 1).min(*len)));
                }
            }
            names
        }
        Kind::Peaks(fs, _) | Kind::Tss(fs, _, _) => fs.names.clone(),
    };
    adata.set_var_names(DataFrameIndex::from(var_names))?;
    if let Kind::Tss(fs, _, _) = &kind {
        use polars::prelude::{DataFrame, NamedFrom, Series};
        let col = |name: &str, v: Vec<String>| Series::new(name.into(), v).into();
        let var = DataFrame::new(fs.extra.len(), vec![
            col("gene_name", fs.extra.iter().map(|e| e.gene_name.clone()).collect()),
            col("chrom", fs.extra.iter().map(|e| e.chrom.clone()).collect()),
            Series::new("tss".into(), fs.extra.iter().map(|e| e.tss).collect::<Vec<u64>>()).into(),
            col("strand", fs.extra.iter().map(|e| e.strand.clone()).collect()),
        ])?;
        adata.set_var(var)?;
    }
    let uns = adata.uns();
    uns.add("tool", env!("CARGO_PKG_NAME").to_string())?;
    uns.add("tool_version", env!("CARGO_PKG_VERSION").to_string())?;
    uns.add("binarized", a.binarize)?;
    uns.add("standard", a.standard.clone())?;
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
    v.lap("write store");
    Ok(())
}
