//! cellPeakCall-atac-rs: per-cluster MACS3 peak calling and the ArchR-style (arch05) fixed-width union.
//!
//! One streaming pass over a fragments.tsv.gz writes the two Tn5 insertion sites of every fragment
//! into a per-cluster gzipped BED. MACS3 (external binary) runs once per cluster. The per-cluster
//! summits are merged greedily by significance into non-overlapping `--width` bp windows
//! (`union.bed`). Windows on contigs missing from `--chrom-sizes` are dropped and counted.

use std::collections::{BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::{mpsc, Mutex};

use anndata::{AnnData, AnnDataOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{anyhow, bail, Context, Result};
use clap::{ArgGroup, Parser};
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use polars::prelude::DataFrame;
use rayon::prelude::*;

#[derive(Parser, Debug)]
#[command(
    name = "cellPeakCall-atac",
    version,
    about = "Per-cluster MACS3 peak calling plus a fixed-width union peak set for cellCountMatrix-atac --peaks",
    group(ArgGroup::new("labels").required(true).args(["clusters", "zarr"]))
)]
struct Args {
    #[arg(long, help = "fragments.tsv.gz (chrom, start, end, barcode, ...)")]
    fragments: PathBuf,
    #[arg(long, help = "2-column barcode<TAB>cluster file")]
    clusters: Option<PathBuf>,
    #[arg(long, requires = "obs_key", help = "AnnData zarr store; barcodes = obs names")]
    zarr: Option<PathBuf>,
    #[arg(long, requires = "zarr", help = "obs column with cluster labels")]
    obs_key: Option<String>,
    #[arg(long, help = "2-column chrom<TAB>size file")]
    chrom_sizes: PathBuf,
    #[arg(long, help = "BED; windows overlapping it are never called")]
    blacklist: Option<PathBuf>,
    #[arg(long, help = "output directory (created)")]
    outdir: PathBuf,
    #[arg(
        long,
        default_value = "50",
        help = "skip clusters with fewer cells: a number, or `auto[:FRAGMENTS]` (keep clusters whose pseudobulk has at least FRAGMENTS fragments, default 90 per Mb of --chrom-sizes, about 250000 for mm10, and at least 10 cells)"
    )]
    min_cells: String,
    #[arg(long, default_value_t = 0.05, help = "MACS3 q-value cutoff")]
    q: f64,
    #[arg(long, default_value_t = 501, help = "union window width in bp")]
    width: u64,
    #[arg(long, default_value = "macs3", help = "MACS3 executable")]
    macs3: String,
    #[arg(short = 'p', long, default_value_t = 1, help = "threads; the fragment split compresses and MACS3 runs on max(1, p-1) workers")]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
}

/// Pseudobulk depth `--min-cells auto` asks for, in fragments per Mb of `--chrom-sizes` (MACS3 works
/// on the density of insertion sites, so the count follows the genome size: about 245000 for mm10,
/// 280000 for hg38; a one-chromosome run needs proportionally fewer). Below it the peaks of SHARE-seq
/// brain clusters fall to 0.67-0.92 precision against the published peaks (>= 0.95 above it) and MACS3
/// on 10x brain subsamples loses top-peak recall (docs/benchmarks/peakcall_min_cells_auto.md).
const AUTO_FRAGMENTS_PER_MB: f64 = 90.0;
/// Clusters below this many cells are never kept by `auto`, whatever their depth.
const AUTO_MIN_CELLS_FLOOR: usize = 10;

/// Which clusters are called: a fixed cell count (default 50) or a pseudobulk fragment depth.
#[derive(Debug, Clone, PartialEq)]
enum MinCells {
    Fixed(usize),
    Auto { fragments: u64 },
}

/// `gsize`: total length of `--chrom-sizes`, which scales the default depth of `auto`.
fn parse_min_cells(s: &str, gsize: u64) -> Result<MinCells> {
    let s = s.trim();
    if s == "auto" {
        return Ok(MinCells::Auto { fragments: (AUTO_FRAGMENTS_PER_MB * gsize as f64 / 1e6).round().max(1.0) as u64 });
    }
    if let Some(f) = s.strip_prefix("auto:") {
        let fragments: u64 = f.parse().with_context(|| format!("--min-cells auto:FRAGMENTS needs a whole number, got {f:?}"))?;
        if fragments == 0 {
            bail!("--min-cells auto:FRAGMENTS must be >= 1");
        }
        return Ok(MinCells::Auto { fragments });
    }
    Ok(MinCells::Fixed(s.parse().with_context(|| format!("--min-cells needs a number or auto[:FRAGMENTS], got {s:?}"))?))
}

impl MinCells {
    /// Smallest cluster that is split out in the single fragment pass.
    fn cell_floor(&self) -> usize {
        match self {
            MinCells::Fixed(n) => *n,
            MinCells::Auto { .. } => AUTO_MIN_CELLS_FLOOR,
        }
    }

    /// After the pass: which of the split clusters are called (depth rule of `auto`; `Fixed` keeps all).
    fn keep_by_depth(&self, fragments: &[u64]) -> Vec<bool> {
        match self {
            MinCells::Fixed(_) => vec![true; fragments.len()],
            MinCells::Auto { fragments: f } => fragments.iter().map(|&n| n >= *f).collect(),
        }
    }
}

#[derive(Debug, Clone)]
struct Peak {
    chrom: String,
    summit: u64,
    fold: f64,
    q: f64,
    cluster: usize,
}

#[derive(Debug, Clone, PartialEq)]
struct Window {
    chrom: String,
    start: u64,
    end: u64,
    cluster: usize,
    q: f64,
}

#[derive(Debug, Default)]
struct Union {
    windows: Vec<Window>,
    off_contig: usize,
    blacklisted: usize,
    out_of_bounds: usize,
}

/// Merged, sorted blacklist intervals per chromosome.
#[derive(Debug, Default)]
struct Blacklist(HashMap<String, Vec<(u64, u64)>>);

impl Blacklist {
    fn from_bed(path: &Path) -> Result<Self> {
        let mut m: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
        let f = File::open(path).with_context(|| format!("open {}", path.display()))?;
        for (n, line) in BufReader::new(f).lines().enumerate() {
            let line = line?;
            if line.trim().is_empty() || line.starts_with('#') || line.starts_with("track") {
                continue;
            }
            let mut it = line.split('\t');
            let (Some(c), Some(s), Some(e)) = (it.next(), it.next(), it.next()) else {
                bail!("{}:{}: expected >=3 tab-separated columns", path.display(), n + 1);
            };
            let s: u64 = s.parse().with_context(|| format!("{}:{}: bad start", path.display(), n + 1))?;
            let e: u64 = e.parse().with_context(|| format!("{}:{}: bad end", path.display(), n + 1))?;
            m.entry(c.to_string()).or_default().push((s, e));
        }
        for v in m.values_mut() {
            v.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            *v = merged;
        }
        Ok(Blacklist(m))
    }

    /// True if [start, end) overlaps any interval.
    fn hits(&self, chrom: &str, start: u64, end: u64) -> bool {
        let Some(v) = self.0.get(chrom) else { return false };
        let i = v.partition_point(|&(_, e)| e <= start);
        i < v.len() && v[i].0 < end
    }
}

/// Greedy arch05 union. Peaks are visited by q (desc), fold (desc), then position; each summit
/// becomes a `width` bp window centred on it, kept unless it lies within `width` bp of a window
/// already kept on the same chromosome. Windows that overlap the blacklist or do not fit the
/// chromosome are skipped before the overlap test. Windows on contigs absent from `sizes` take part
/// in the greedy pass and are dropped (and counted) afterwards. Output is sorted by `sizes` order,
/// then start.
fn arch_union(mut peaks: Vec<Peak>, width: u64, sizes: &[(String, u64)], bl: &Blacklist) -> Union {
    let len_of: HashMap<&str, u64> = sizes.iter().map(|(c, l)| (c.as_str(), *l)).collect();
    peaks.sort_by(|a, b| {
        b.q.total_cmp(&a.q)
            .then(b.fold.total_cmp(&a.fold))
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then(a.summit.cmp(&b.summit))
            .then(a.cluster.cmp(&b.cluster))
    });
    let half = width / 2;
    let mut out = Union::default();
    let mut kept: HashMap<String, BTreeSet<u64>> = HashMap::new();
    let mut windows: Vec<Window> = Vec::new();
    for p in peaks {
        if p.summit < half {
            out.out_of_bounds += 1;
            continue;
        }
        let start = p.summit - half;
        let end = start + width;
        if len_of.get(p.chrom.as_str()).is_some_and(|&l| end > l) {
            out.out_of_bounds += 1;
            continue;
        }
        if bl.hits(&p.chrom, start, end) {
            out.blacklisted += 1;
            continue;
        }
        let set = kept.entry(p.chrom.clone()).or_default();
        let lo = start.saturating_sub(width - 1);
        if set.range(lo..start + width).next().is_some() {
            continue;
        }
        set.insert(start);
        windows.push(Window { chrom: p.chrom, start, end, cluster: p.cluster, q: p.q });
    }
    let order: HashMap<&str, usize> = sizes.iter().enumerate().map(|(i, (c, _))| (c.as_str(), i)).collect();
    let before = windows.len();
    windows.retain(|w| order.contains_key(w.chrom.as_str()));
    out.off_contig = before - windows.len();
    windows.sort_by_key(|w| (order[w.chrom.as_str()], w.start));
    out.windows = windows;
    out
}

fn read_chrom_sizes(path: &Path) -> Result<Vec<(String, u64)>> {
    let text = fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
    let mut out = Vec::new();
    for line in text.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
        let mut f = line.split('\t');
        let (Some(n), Some(l)) = (f.next(), f.next()) else { bail!("bad chrom-sizes line: {line}") };
        out.push((n.to_string(), l.trim().parse().with_context(|| format!("bad length in: {line}"))?));
    }
    if out.is_empty() {
        bail!("{}: no contigs", path.display());
    }
    Ok(out)
}

fn read_cluster_tsv(path: &Path) -> Result<HashMap<String, String>> {
    let f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut out: HashMap<String, String> = HashMap::new();
    for (n, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 2 {
            bail!("{}:{}: expected 2 tab-separated columns, got {}", path.display(), n + 1, f.len());
        }
        if let Some(prev) = out.insert(f[0].to_string(), f[1].to_string()) {
            if prev != f[1] {
                bail!("{}: barcode {:?} assigned to two clusters ({prev:?}, {:?})", path.display(), f[0], f[1]);
            }
        }
    }
    Ok(out)
}

fn read_zarr_labels(path: &Path, key: &str) -> Result<HashMap<String, String>> {
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open(path).context("open zarr")?).context("open AnnData")?;
    let names: Vec<String> = ad.obs_names().into_vec();
    let obs: DataFrame = {
        let mut g = ad.get_obs().lock();
        g.as_mut().context("obs missing")?.data().context("read obs")?.clone()
    };
    let col = obs.column(key).with_context(|| format!("obs column '{key}' not found"))?;
    let mut out = HashMap::new();
    for (i, name) in names.iter().enumerate() {
        let Ok(v) = col.get(i) else { continue };
        if v.is_null() {
            continue;
        }
        let label = v.get_str().map(str::to_string).unwrap_or_else(|| v.to_string().trim_matches('"').to_string());
        if label != "-1" {
            out.insert(name.clone(), label);
        }
    }
    Ok(out)
}

fn safe_name(s: &str) -> String {
    s.chars().map(|c| if c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.') { c } else { '_' }).collect()
}

/// Per-cluster narrowPeak -> peaks with absolute summit position.
fn read_narrowpeak(path: &Path, cluster: usize) -> Result<Vec<Peak>> {
    let f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut out = Vec::new();
    for (n, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') || line.starts_with("track") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 10 {
            bail!("{}:{}: narrowPeak needs 10 columns, got {}", path.display(), n + 1, f.len());
        }
        let bad = |what: &str| format!("{}:{}: bad {what}", path.display(), n + 1);
        let start: u64 = f[1].parse().with_context(|| bad("start"))?;
        let off: u64 = f[9].parse().with_context(|| bad("summit offset"))?;
        out.push(Peak {
            chrom: f[0].to_string(),
            summit: start + off,
            fold: f[6].parse().with_context(|| bad("fold change"))?,
            q: f[8].parse().with_context(|| bad("-log10 q"))?,
            cluster,
        });
    }
    Ok(out)
}

struct Split {
    /// kept cluster labels, in index order
    labels: Vec<String>,
    cells: Vec<usize>,
    fragments: Vec<u64>,
    sites: Vec<u64>,
    bed: Vec<PathBuf>,
}

/// One pass over the fragments. Each fragment of a kept cluster writes its two Tn5 insertion sites
/// (`start` and `end - 1`, 1 bp) to that cluster's gzipped BED under `tmp`.
fn split_sites(
    fragments: &Path,
    barcode_cluster: &HashMap<String, String>,
    rule: &MinCells,
    tmp: &Path,
    threads: usize,
) -> Result<Split> {
    let mut cells: HashMap<&str, usize> = HashMap::new();
    for c in barcode_cluster.values() {
        *cells.entry(c.as_str()).or_default() += 1;
    }
    let floor = rule.cell_floor();
    let mut kept: Vec<(&str, usize)> = cells.iter().filter(|(_, &n)| n >= floor).map(|(c, &n)| (*c, n)).collect();
    kept.sort_by(|a, b| a.0.cmp(b.0));
    let mut skipped: Vec<(String, usize, Option<u64>)> = cells
        .iter()
        .filter(|(_, &n)| n < floor)
        .map(|(c, &n)| (c.to_string(), n, None))
        .collect();
    if kept.is_empty() {
        bail!("no cluster has >= {floor} cells");
    }
    let mut seen: HashMap<String, &str> = HashMap::new();
    for (c, _) in &kept {
        if let Some(other) = seen.insert(safe_name(c), c) {
            bail!("clusters {other:?} and {c:?} map to the same file name; rename one");
        }
    }
    let idx: HashMap<&str, usize> = kept.iter().enumerate().map(|(i, (c, _))| (*c, i)).collect();
    let bc_idx: HashMap<&[u8], usize> = barcode_cluster
        .iter()
        .filter_map(|(b, c)| idx.get(c.as_str()).map(|&i| (b.as_bytes(), i)))
        .collect();

    let mut bed = Vec::new();
    let mut writers = Vec::new();
    for (c, _) in &kept {
        let p = tmp.join(format!("{}.sites.bed.gz", safe_name(c)));
        let f = File::create(&p).with_context(|| format!("create {}", p.display()))?;
        writers.push(Mutex::new(GzEncoder::new(BufWriter::new(f), Compression::fast())));
        bed.push(p);
    }
    let k = kept.len();
    let mut fragments_n = vec![0u64; k];
    let mut sites_n = vec![0u64; k];
    let f = File::open(fragments).with_context(|| format!("open {}", fragments.display()))?;

    // One thread decodes and parses; the sites go in per-cluster text buffers, and `workers` threads compress
    // the full buffers into the cluster files (deflate of the sites costs as much as the decode). A cluster file
    // has its blocks in arrival order: MACS3 sorts the sites itself.
    const FLUSH_AT: usize = 1 << 20;
    let workers = threads.saturating_sub(1).max(1);
    let (tx, rx) = mpsc::sync_channel::<(usize, Vec<u8>)>(4 * workers);
    let rx = Mutex::new(rx);
    let num = |b: &[u8]| std::str::from_utf8(b).ok().and_then(|t| t.parse::<u64>().ok());
    std::thread::scope(|scope| -> Result<()> {
        let compress: Vec<_> = (0..workers)
            .map(|_| {
                scope.spawn(|| -> Option<std::io::Error> {
                    let mut err = None;
                    loop {
                        let Ok((c, buf)) = rx.lock().unwrap().recv() else { return err };
                        if err.is_none() {
                            err = writers[c].lock().unwrap().write_all(&buf).err(); // keep draining after an error
                        }
                    }
                })
            })
            .collect();
        let read = (|| -> Result<()> {
            let mut bufs: Vec<Vec<u8>> = (0..k).map(|_| Vec::with_capacity(FLUSH_AT + 512)).collect();
            let mut rd = BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f));
            let mut raw = Vec::new();
            let mut n = 0usize;
            loop {
                raw.clear();
                if rd.read_until(b'\n', &mut raw)? == 0 {
                    break;
                }
                n += 1;
                let mut line = raw.strip_suffix(b"\n").unwrap_or(&raw);
                line = line.strip_suffix(b"\r").unwrap_or(line);
                if line.is_empty() || line[0] == b'#' {
                    continue;
                }
                let mut it = line.split(|&b| b == b'\t');
                let (Some(chrom), Some(s), Some(e), Some(bc)) = (it.next(), it.next(), it.next(), it.next()) else {
                    bail!("{}:{n}: expected >=4 tab-separated columns", fragments.display());
                };
                let Some(&c) = bc_idx.get(bc) else { continue };
                let s = num(s).ok_or_else(|| anyhow!("{}:{n}: bad start", fragments.display()))?;
                let e = num(e).ok_or_else(|| anyhow!("{}:{n}: bad end", fragments.display()))?;
                if e <= s {
                    continue;
                }
                let b = &mut bufs[c];
                b.extend_from_slice(chrom);
                write!(b, "\t{s}\t{}\n", s + 1)?;
                b.extend_from_slice(chrom);
                write!(b, "\t{}\t{e}\n", e - 1)?;
                fragments_n[c] += 1;
                sites_n[c] += 2;
                if b.len() >= FLUSH_AT {
                    let full = std::mem::replace(b, Vec::with_capacity(FLUSH_AT + 512));
                    tx.send((c, full)).map_err(|_| anyhow!("compression threads stopped"))?;
                }
            }
            for (c, b) in bufs.into_iter().enumerate() {
                if !b.is_empty() {
                    tx.send((c, b)).map_err(|_| anyhow!("compression threads stopped"))?;
                }
            }
            Ok(())
        })();
        drop(tx);
        let mut failed = None;
        for h in compress {
            failed = failed.or(h.join().map_err(|_| anyhow!("compression thread panicked"))?);
        }
        read?;
        failed.map_or(Ok(()), |e| Err(anyhow!(e).context("write cluster sites")))
    })?;
    for w in writers {
        w.into_inner().unwrap().finish()?.flush()?;
    }
    let keep = rule.keep_by_depth(&fragments_n);
    let mut sp = Split { labels: vec![], cells: vec![], fragments: vec![], sites: vec![], bed: vec![] };
    for (i, (c, n)) in kept.iter().enumerate() {
        if keep[i] {
            sp.labels.push(c.to_string());
            sp.cells.push(*n);
            sp.fragments.push(fragments_n[i]);
            sp.sites.push(sites_n[i]);
            sp.bed.push(bed[i].clone());
        } else {
            fs::remove_file(&bed[i])?;
            skipped.push((c.to_string(), *n, Some(fragments_n[i])));
        }
    }
    report_selection(rule, &sp, &mut skipped);
    if sp.labels.is_empty() {
        bail!("no cluster reaches --min-cells {}", describe(rule));
    }
    Ok(sp)
}

fn describe(rule: &MinCells) -> String {
    match rule {
        MinCells::Fixed(n) => n.to_string(),
        MinCells::Auto { fragments } => format!("auto (>= {fragments} fragments and >= {AUTO_MIN_CELLS_FLOOR} cells)"),
    }
}

/// stderr: the rule, the effective minimum cluster size it gave, and every skipped cluster.
fn report_selection(rule: &MinCells, sp: &Split, skipped: &mut [(String, usize, Option<u64>)]) {
    skipped.sort_by(|a, b| a.0.cmp(&b.0));
    if let MinCells::Auto { .. } = rule {
        let smallest = sp.cells.iter().min().copied().unwrap_or(0);
        let largest_skipped = skipped.iter().map(|s| s.1).max().unwrap_or(0);
        eprintln!(
            "min-cells {}; {} kept (smallest {smallest} cells), {} skipped (largest {largest_skipped} cells)",
            describe(rule),
            sp.labels.len(),
            skipped.len()
        );
    }
    if skipped.is_empty() {
        return;
    }
    let list: Vec<String> = skipped
        .iter()
        .map(|(c, n, f)| match f {
            Some(f) => format!("{c} ({n} cells, {f} fragments)"),
            None => format!("{c} ({n} cells)"),
        })
        .collect();
    let why = match rule {
        MinCells::Fixed(n) => format!("with < {n} cells skipped"),
        MinCells::Auto { fragments } => {
            format!("skipped (auto: < {fragments} fragments or < {AUTO_MIN_CELLS_FLOOR} cells)")
        }
    };
    eprintln!("note: {} cluster(s) {why}: {}", skipped.len(), list.join(", "));
}

/// Run MACS3 on one cluster's sites; returns the final narrowPeak path.
fn run_macs3(
    macs3: &str,
    sites: &Path,
    name: &str,
    gsize: u64,
    q: f64,
    tmp: &Path,
    out_dir: &Path,
) -> Result<PathBuf> {
    let work = tmp.join(format!("{name}.macs"));
    fs::create_dir_all(&work)?;
    let o = Command::new(macs3)
        .args(["callpeak", "-t"])
        .arg(sites)
        .args(["-f", "BED", "-g"])
        .arg(gsize.to_string())
        .args(["--nomodel", "--shift", "-75", "--extsize", "150", "-q"])
        .arg(q.to_string())
        .args(["--keep-dup", "all", "-n", name, "--outdir"])
        .arg(&work)
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .output()
        .with_context(|| format!("run {macs3} (is MACS3 installed? use --macs3 <path>)"))?;
    if !o.status.success() {
        let err = String::from_utf8_lossy(&o.stderr);
        let tail: Vec<&str> = err.lines().rev().take(8).collect();
        bail!("macs3 failed for cluster {name} ({}):\n{}", o.status, tail.into_iter().rev().collect::<Vec<_>>().join("\n"));
    }
    let dst = out_dir.join(format!("{name}.narrowPeak"));
    fs::rename(work.join(format!("{name}_peaks.narrowPeak")), &dst)
        .with_context(|| format!("macs3 wrote no narrowPeak for cluster {name}"))?;
    fs::remove_dir_all(&work)?;
    Ok(dst)
}

/// Number of insertion sites of `bed_gz` that fall inside the union windows.
fn sites_in_union(bed_gz: &Path, starts: &HashMap<&str, (Vec<u64>, u64)>) -> Result<u64> {
    let f = File::open(bed_gz)?;
    let mut n = 0u64;
    for line in BufReader::new(MultiGzDecoder::new(f)).lines() {
        let line = line?;
        let mut it = line.split('\t');
        let (Some(c), Some(p)) = (it.next(), it.next()) else { continue };
        let Some((st, width)) = starts.get(c) else { continue };
        let p: u64 = p.parse()?;
        let i = st.partition_point(|&s| s <= p);
        if i > 0 && p < st[i - 1] + width {
            n += 1;
        }
    }
    Ok(n)
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellPeakCall-atac: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellPeakCall-atac", a.verbose.count);
    if a.width < 2 {
        bail!("--width must be >= 2");
    }
    let sizes = read_chrom_sizes(&a.chrom_sizes)?;
    let gsize: u64 = sizes.iter().map(|(_, l)| *l).sum();
    let bl = match &a.blacklist {
        Some(p) => Blacklist::from_bed(p)?,
        None => Blacklist::default(),
    };
    let barcode_cluster = match (&a.clusters, &a.zarr, &a.obs_key) {
        (Some(p), None, _) => read_cluster_tsv(p)?,
        (None, Some(z), Some(k)) => read_zarr_labels(z, k)?,
        _ => bail!("give either --clusters or --zarr with --obs-key"),
    };
    if barcode_cluster.is_empty() {
        bail!("no barcode has a cluster label");
    }

    let clusters_dir = a.outdir.join("clusters");
    let tmp = a.outdir.join("tmp");
    fs::create_dir_all(&clusters_dir).with_context(|| format!("create {}", clusters_dir.display()))?;
    fs::create_dir_all(&tmp)?;

    let rule = parse_min_cells(&a.min_cells, gsize)?;
    let sp = split_sites(&a.fragments, &barcode_cluster, &rule, &tmp, a.threads)?;
    v.lap("split fragments by cluster");
    let k = sp.labels.len();
    eprintln!("{k} clusters, {} fragments", sp.fragments.iter().sum::<u64>());

    let workers = a.threads.saturating_sub(1).max(1);
    if v.enabled(Level::High) {
        v.high(format_args!("macs3 {}, q {}, {workers} worker(s)", a.macs3, a.q));
    }
    let pool = rayon::ThreadPoolBuilder::new().num_threads(workers).build()?;
    let results: Vec<Result<PathBuf>> = pool.install(|| {
        (0..k)
            .into_par_iter()
            .map(|c| run_macs3(&a.macs3, &sp.bed[c], &safe_name(&sp.labels[c]), gsize, a.q, &tmp, &clusters_dir))
            .collect()
    });
    let mut peaks = Vec::new();
    let mut per_cluster_peaks = vec![0usize; k];
    for (c, r) in results.into_iter().enumerate() {
        let p = read_narrowpeak(&r?, c)?;
        per_cluster_peaks[c] = p.len();
        peaks.extend(p);
    }
    v.lap("MACS3 per cluster");

    let un = arch_union(peaks, a.width, &sizes, &bl);
    v.lap("union of peaks");
    if un.off_contig > 0 {
        eprintln!("note: {} peaks dropped (contig not in --chrom-sizes)", un.off_contig);
    }
    if un.blacklisted > 0 {
        eprintln!("note: {} peaks skipped (overlap --blacklist)", un.blacklisted);
    }
    if un.out_of_bounds > 0 {
        eprintln!("note: {} peaks skipped (window does not fit the chromosome)", un.out_of_bounds);
    }

    let mut bed = BufWriter::new(File::create(a.outdir.join("union.bed"))?);
    for w in &un.windows {
        let score = (w.q * 10.0).round().clamp(0.0, 1000.0) as u32;
        writeln!(bed, "{}\t{}\t{}\t{}\t{}", w.chrom, w.start, w.end, sp.labels[w.cluster], score)?;
    }
    bed.flush()?;

    let mut by_chrom: HashMap<&str, (Vec<u64>, u64)> = HashMap::new();
    for w in &un.windows {
        by_chrom.entry(w.chrom.as_str()).or_insert_with(|| (Vec::new(), a.width)).0.push(w.start);
    }
    let in_union: Vec<u64> = pool.install(|| {
        sp.bed.par_iter().map(|p| sites_in_union(p, &by_chrom)).collect::<Result<Vec<u64>>>()
    })?;
    let mut owned = vec![0usize; k];
    for w in &un.windows {
        owned[w.cluster] += 1;
    }
    let mut s = BufWriter::new(File::create(a.outdir.join("summary.tsv"))?);
    writeln!(s, "cluster\tcells\tfragments\tpeaks\tunion_peaks\tfrip")?;
    for c in 0..k {
        let frip = if sp.sites[c] > 0 { in_union[c] as f64 / sp.sites[c] as f64 } else { 0.0 };
        writeln!(s, "{}\t{}\t{}\t{}\t{}\t{:.4}", sp.labels[c], sp.cells[c], sp.fragments[c], per_cluster_peaks[c], owned[c], frip)?;
    }
    let tot_sites: u64 = sp.sites.iter().sum();
    let tot_frip = if tot_sites > 0 { in_union.iter().sum::<u64>() as f64 / tot_sites as f64 } else { 0.0 };
    writeln!(
        s,
        "union\t{}\t{}\t{}\t{}\t{:.4}",
        sp.cells.iter().sum::<usize>(),
        sp.fragments.iter().sum::<u64>(),
        per_cluster_peaks.iter().sum::<usize>(),
        un.windows.len(),
        tot_frip
    )?;
    s.flush()?;

    fs::remove_dir_all(&tmp).map_err(|e| anyhow!("remove {}: {e}", tmp.display()))?;
    eprintln!("{} union peaks ({} bp) -> {}", un.windows.len(), a.width, a.outdir.join("union.bed").display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn peak(chrom: &str, summit: u64, q: f64, cluster: usize) -> Peak {
        Peak { chrom: chrom.into(), summit, fold: 5.0, q, cluster }
    }
    fn sizes() -> Vec<(String, u64)> {
        vec![("chr1".into(), 10_000), ("chr2".into(), 10_000)]
    }

    #[test]
    fn min_cells_parses_number_auto_and_auto_with_depth() {
        let g = 2_730_000_000;
        assert_eq!(parse_min_cells("50", g).unwrap(), MinCells::Fixed(50));
        assert_eq!(parse_min_cells("0", g).unwrap(), MinCells::Fixed(0));
        assert_eq!(parse_min_cells("auto:250000", g).unwrap(), MinCells::Auto { fragments: 250_000 });
        for bad in ["", "auto:", "auto:0", "auto:1.5", "autos", "-3", "5x"] {
            assert!(parse_min_cells(bad, g).is_err(), "{bad:?} should be rejected");
        }
    }

    #[test]
    fn auto_depth_scales_with_the_genome_length() {
        // 90 fragments per Mb: mm10 (2.73 Gb) about 245k, a 249 Mb chromosome 22k, never 0.
        assert_eq!(parse_min_cells("auto", 2_730_000_000).unwrap(), MinCells::Auto { fragments: 245_700 });
        assert_eq!(parse_min_cells("auto", 248_956_422).unwrap(), MinCells::Auto { fragments: 22_406 });
        assert_eq!(parse_min_cells("auto", 100).unwrap(), MinCells::Auto { fragments: 1 });
    }

    #[test]
    fn fixed_rule_filters_on_cells_only_and_auto_on_depth_with_a_cell_floor() {
        let fixed = MinCells::Fixed(50);
        assert_eq!(fixed.cell_floor(), 50);
        assert_eq!(fixed.keep_by_depth(&[0, 5, 1_000_000]), vec![true, true, true]);
        let auto = MinCells::Auto { fragments: 1000 };
        assert_eq!(auto.cell_floor(), AUTO_MIN_CELLS_FLOOR);
        assert_eq!(auto.keep_by_depth(&[999, 1000, 1001]), vec![false, true, true]);
    }

    #[test]
    fn selection_report_names_skipped_clusters_and_the_effective_minimum() {
        let sp = Split { labels: vec!["A".into()], cells: vec![80], fragments: vec![5], sites: vec![10], bed: vec![] };
        let mut skipped = vec![("Z".to_string(), 12, Some(300)), ("B".to_string(), 3, None)];
        report_selection(&MinCells::Auto { fragments: 1000 }, &sp, &mut skipped);
        assert_eq!(skipped[0].0, "B"); // sorted by label
        assert_eq!(describe(&MinCells::Fixed(50)), "50");
        assert!(describe(&MinCells::Auto { fragments: 1000 }).starts_with("auto (>= 1000 fragments"));
    }

    #[test]
    fn greedy_keeps_most_significant_and_rejects_neighbours_within_width() {
        // 1000 (q 9) wins; 1400 (dist 400 < 501) and 1500 (500 < 501) rejected; 1501 (501) kept.
        let peaks = vec![
            peak("chr1", 1400, 20.0, 0),
            peak("chr1", 1000, 30.0, 1),
            peak("chr1", 1500, 10.0, 0),
            peak("chr1", 1501, 5.0, 0),
        ];
        let u = arch_union(peaks, 501, &sizes(), &Blacklist::default());
        let starts: Vec<u64> = u.windows.iter().map(|w| w.start).collect();
        assert_eq!(starts, vec![750, 1251]);
        assert!(u.windows.iter().all(|w| w.end - w.start == 501));
        assert_eq!(u.windows[0].cluster, 1);
    }

    #[test]
    fn output_is_sorted_by_sizes_order_and_never_overlaps() {
        let peaks = vec![
            peak("chr2", 500, 9.0, 0),
            peak("chr1", 9000, 9.0, 0),
            peak("chr1", 600, 8.0, 0),
            peak("chr1", 1200, 7.0, 1),
        ];
        let u = arch_union(peaks, 501, &sizes(), &Blacklist::default());
        let got: Vec<(&str, u64)> = u.windows.iter().map(|w| (w.chrom.as_str(), w.start)).collect();
        assert_eq!(got, vec![("chr1", 350), ("chr1", 950), ("chr1", 8750), ("chr2", 250)]);
        for p in u.windows.windows(2) {
            if p[0].chrom == p[1].chrom {
                assert!(p[1].start >= p[0].end);
            }
        }
    }

    #[test]
    fn off_contig_windows_are_dropped_and_counted() {
        let peaks = vec![peak("chrUn_x", 1000, 9.0, 0), peak("chrUn_x", 3000, 9.0, 0), peak("chr1", 1000, 9.0, 0)];
        let u = arch_union(peaks, 501, &sizes(), &Blacklist::default());
        assert_eq!(u.off_contig, 2);
        assert_eq!(u.windows.len(), 1);
        assert_eq!(u.windows[0].chrom, "chr1");
    }

    #[test]
    fn windows_outside_the_chromosome_are_skipped() {
        let peaks = vec![peak("chr1", 100, 9.0, 0), peak("chr1", 9900, 9.0, 0), peak("chr1", 5000, 9.0, 0)];
        let u = arch_union(peaks, 501, &sizes(), &Blacklist::default());
        assert_eq!(u.out_of_bounds, 2);
        assert_eq!(u.windows.len(), 1);
    }

    #[test]
    fn blacklisted_window_is_skipped_and_does_not_suppress_a_neighbour() {
        let mut m = HashMap::new();
        m.insert("chr1".to_string(), vec![(900, 1100)]);
        let bl = Blacklist(m);
        // 1000 hits the blacklist (window 750..1251). 1300 (window 1050..1551) also overlaps 900..1100.
        // 2000 does not.
        let peaks = vec![peak("chr1", 1000, 30.0, 0), peak("chr1", 1300, 20.0, 0), peak("chr1", 2000, 10.0, 0)];
        let u = arch_union(peaks, 501, &sizes(), &bl);
        assert_eq!(u.blacklisted, 2);
        assert_eq!(u.windows.len(), 1);
        assert_eq!(u.windows[0].start, 1750);
    }

    #[test]
    fn blacklist_merges_overlapping_intervals() {
        let dir = std::env::temp_dir().join(format!("scpeakcall_bl_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let p = dir.join("bl.bed");
        fs::write(&p, "chr1\t100\t300\nchr1\t250\t400\nchr1\t1000\t1100\n").unwrap();
        let bl = Blacklist::from_bed(&p).unwrap();
        assert_eq!(bl.0["chr1"], vec![(100, 400), (1000, 1100)]);
        assert!(bl.hits("chr1", 390, 500));
        assert!(!bl.hits("chr1", 400, 500));
        assert!(!bl.hits("chr3", 0, 10));
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn narrowpeak_summit_is_start_plus_offset() {
        let dir = std::env::temp_dir().join(format!("scpeakcall_np_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let p = dir.join("a.narrowPeak");
        fs::write(&p, "chr1\t1000\t1300\tpk1\t50\t.\t6.5\t10.1\t8.2\t120\n").unwrap();
        let v = read_narrowpeak(&p, 3).unwrap();
        assert_eq!((v[0].summit, v[0].cluster), (1120, 3));
        assert_eq!((v[0].fold, v[0].q), (6.5, 8.2));
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn sites_in_union_counts_half_open_windows() {
        let dir = std::env::temp_dir().join(format!("scpeakcall_fr_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let p = dir.join("s.bed.gz");
        let mut w = GzEncoder::new(File::create(&p).unwrap(), Compression::fast());
        // window [100, 601): 100 and 600 are in, 99 and 601 are out; chr2 has no window.
        for pos in [99u64, 100, 600, 601] {
            writeln!(w, "chr1\t{pos}\t{}", pos + 1).unwrap();
        }
        writeln!(w, "chr2\t100\t101").unwrap();
        w.finish().unwrap();
        let mut m: HashMap<&str, (Vec<u64>, u64)> = HashMap::new();
        m.insert("chr1", (vec![100], 501));
        assert_eq!(sites_in_union(&p, &m).unwrap(), 2);
        fs::remove_dir_all(&dir).unwrap();
    }
}
