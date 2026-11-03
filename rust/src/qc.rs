//! scQC: per-cell QC metrics from a tabix-indexed 10x fragments file, written as a TSV.
//!
//! One pass per contig (contigs run in parallel). Per barcode: fragment count, mean/median fragment
//! length, nucleosome ratio, and optionally FRiP and TSS enrichment. FRiP and TSS enrichment follow
//! SnapATAC2 v2.10.0 (`snapatac2-core/src/preprocessing/qc.rs`); rules in docs/SPEC.md, "scQC".
//! Both fragment ends are Tn5 insertions (0-based `start` and `end - 1`); the `count` column is ignored.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};
use clap::Parser;
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rust_htslib::tbx::{self, Read};

/// TSS profile: promoter = `[tss - WINDOW, tss + WINDOW]`, centre = `2 * HALF + 1` bases at the TSS,
/// flank = outer `FLANK` bases on each side.
const WINDOW: i64 = 2000;
const FLANK: i64 = 100;
const HALF: i64 = 5;
/// Fragment lengths below this go in a dense histogram, longer ones in a sorted overflow list.
const HIST: usize = 1024;

#[derive(Parser, Debug)]
#[command(
    name = "scQC",
    version,
    about = "Per-cell QC metrics (fragment stats, FRiP, TSS enrichment) from a 10x fragments.tsv.gz"
)]
struct Args {
    #[arg(short = 'f', long, help = "fragments.tsv.gz (bgzip + tabix; chrom, start, end, barcode, ...)")]
    fragments: String,
    #[arg(short, long, help = "output TSV (one row per barcode)")]
    output: String,
    #[arg(long, help = "peaks BED (adds FRiP)")]
    peaks: Option<String>,
    #[arg(long, help = "TSS file: GTF (.gtf/.gff, .gz ok) or BED (chrom, 0-based TSS, optional strand); adds TSS_enrichment")]
    tss: Option<String>,
    #[arg(long, default_value = "transcript", help = "GTF record type used as TSS: gene | transcript")]
    tss_feature: String,
    #[arg(short = 'p', long, default_value_t = 1, help = "threads")]
    threads: usize,
}

/// Per-barcode accumulator.
#[derive(Default)]
struct Acc {
    n: u64,
    sum_len: u64,
    in_peak: u64,
    centre: u64,
    edge: u64,
    hist: Vec<u32>,
    long: Vec<u32>,
}

impl Acc {
    fn add_len(&mut self, len: u64) {
        self.n += 1;
        self.sum_len += len;
        if (len as usize) < HIST {
            if self.hist.is_empty() {
                self.hist = vec![0; HIST];
            }
            self.hist[len as usize] += 1;
        } else {
            self.long.push(len as u32);
        }
    }

    fn merge(&mut self, o: Acc) {
        self.n += o.n;
        self.sum_len += o.sum_len;
        self.in_peak += o.in_peak;
        self.centre += o.centre;
        self.edge += o.edge;
        if self.hist.is_empty() {
            self.hist = o.hist;
        } else {
            for (a, b) in self.hist.iter_mut().zip(&o.hist) {
                *a += b;
            }
        }
        self.long.extend(o.long);
    }

    /// `k`-th smallest length (0-based). `long` must be sorted.
    fn kth(&self, k: u64) -> u32 {
        let mut seen = 0u64;
        for (len, &c) in self.hist.iter().enumerate() {
            seen += c as u64;
            if seen > k {
                return len as u32;
            }
        }
        self.long[(k - seen) as usize]
    }

    fn median(&mut self) -> f64 {
        self.long.sort_unstable();
        let (n, h) = (self.n, self.n / 2);
        if n % 2 == 1 {
            self.kth(h) as f64
        } else {
            (self.kth(h - 1) as f64 + self.kth(h) as f64) / 2.0
        }
    }

    /// `sum(127 <= l <= 167) / max(1, sum(l < 127))`
    fn nucleosome_ratio(&self) -> f64 {
        if self.hist.is_empty() {
            return 0.0;
        }
        let short: u64 = self.hist[..127].iter().map(|&c| c as u64).sum();
        let nuc: u64 = self.hist[127..=167].iter().map(|&c| c as u64).sum();
        nuc as f64 / short.max(1) as f64
    }
}

/// Merged, sorted, disjoint half-open `[start, end)` peaks per contig.
type Peaks = HashMap<String, Vec<(i64, i64)>>;

fn read_peaks(path: &Path) -> Result<Peaks> {
    let f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut raw: Peaks = HashMap::new();
    for line in BufReader::new(f).lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") || line.starts_with("browser") {
            continue;
        }
        let mut c = line.split('\t');
        let (Some(chrom), Some(s), Some(e)) = (c.next(), c.next(), c.next()) else {
            bail!("{}: malformed peak line: {line}", path.display());
        };
        let s: i64 = s.parse().with_context(|| format!("bad start in: {line}"))?;
        let e: i64 = e.parse().with_context(|| format!("bad end in: {line}"))?;
        raw.entry(chrom.to_string()).or_default().push((s, e));
    }
    for v in raw.values_mut() {
        v.sort_unstable();
        let mut merged: Vec<(i64, i64)> = Vec::with_capacity(v.len());
        for &(s, e) in v.iter() {
            match merged.last_mut() {
                Some(last) if s <= last.1 => last.1 = last.1.max(e),
                _ => merged.push((s, e)),
            }
        }
        *v = merged;
    }
    Ok(raw)
}

fn in_peak(peaks: &[(i64, i64)], pos: i64) -> bool {
    let i = peaks.partition_point(|&(s, _)| s <= pos);
    i > 0 && pos < peaks[i - 1].1
}

/// TSS positions on one contig, sorted; `fwd[i]` is the strand of `pos[i]`.
#[derive(Default)]
struct TssSet {
    pos: Vec<i64>,
    fwd: Vec<bool>,
}

type Tss = HashMap<String, TssSet>;

fn open_text(path: &Path) -> Result<Box<dyn BufRead>> {
    let f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    if path.extension().is_some_and(|e| e == "gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::new(f)))
    }
}

/// GTF `record_type` records (TSS = `start - 1` for `+`, `end - 1` for `-`) or BED rows
/// (`chrom, pos[, strand]`, strand defaults to `+`), chosen by extension. Identical
/// `(chrom, pos, strand)` entries collapse to one: SnapATAC2 counts such a TSS once.
fn read_tss(path: &Path, record_type: &str) -> Result<Tss> {
    let name = path.to_string_lossy().to_lowercase();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    let is_gtf = [".gtf", ".gff", ".gff3"].iter().any(|e| name.ends_with(e));
    let mut rows: HashMap<String, Vec<(i64, bool)>> = HashMap::new();
    for line in open_text(path)?.lines() {
        let line = line?;
        if line.starts_with('#') {
            continue;
        }
        if is_gtf {
            let p: Vec<&str> = line.splitn(9, '\t').collect();
            if p.len() < 9 || p[2] != record_type {
                continue;
            }
            let fwd = match p[6] {
                "+" => true,
                "-" => false,
                s => bail!("{}: strand must be + or -, got {s:?}", path.display()),
            };
            let col = if fwd { p[3] } else { p[4] };
            let v: i64 = col.parse().with_context(|| format!("bad coordinate in: {line}"))?;
            rows.entry(p[0].to_string()).or_default().push((v - 1, fwd));
        } else {
            let p: Vec<&str> = line.trim_end_matches('\n').split('\t').collect();
            if p.len() < 2 {
                continue;
            }
            let v: i64 = p[1].parse().with_context(|| format!("bad position in: {line}"))?;
            rows.entry(p[0].to_string()).or_default().push((v, !(p.len() > 2 && p[2] == "-")));
        }
    }
    Ok(rows
        .into_iter()
        .map(|(chrom, mut v)| {
            v.sort_unstable();
            v.dedup();
            (chrom, TssSet { pos: v.iter().map(|x| x.0).collect(), fwd: v.iter().map(|x| x.1).collect() })
        })
        .collect())
}

fn scan_contig(
    frags: &Path,
    contig: &str,
    peaks: Option<&[(i64, i64)]>,
    tss: Option<&TssSet>,
) -> Result<HashMap<String, Acc>> {
    let mut reader = tbx::Reader::from_path(frags).with_context(|| format!("open {}", frags.display()))?;
    let tid = reader.tid(contig).with_context(|| format!("contig {contig} not in tabix index"))?;
    reader.fetch(tid, 0, i64::MAX as u64).with_context(|| format!("fetch {contig}"))?;
    let mut cells: HashMap<String, Acc> = HashMap::new();
    for rec in reader.records() {
        let rec = rec?;
        let line = std::str::from_utf8(&rec).with_context(|| format!("{contig}: non-UTF-8 fragment line"))?;
        let mut f = line.splitn(5, '\t');
        let (_chrom, start, end, bc) = (f.next(), f.next(), f.next(), f.next());
        let (Some(start), Some(end), Some(bc)) = (start, end, bc) else {
            bail!("{contig}: malformed fragment line: {line}");
        };
        let start: i64 = start.parse().with_context(|| format!("bad start in: {line}"))?;
        let end: i64 = end.parse().with_context(|| format!("bad end in: {line}"))?;
        if end < start {
            bail!("{contig}: fragment end < start: {line}");
        }
        if !cells.contains_key(bc) {
            cells.insert(bc.to_string(), Acc::default());
        }
        let acc = cells.get_mut(bc).expect("just inserted");
        acc.add_len((end - start) as u64);
        for pos in [start, end - 1] {
            if peaks.is_some_and(|p| in_peak(p, pos)) {
                acc.in_peak += 1;
            }
            if let Some(t) = tss {
                let lo = t.pos.partition_point(|&x| x < pos - WINDOW);
                let hi = t.pos.partition_point(|&x| x <= pos + WINDOW);
                for i in lo..hi {
                    let tp = t.pos[i];
                    let off = if t.fwd[i] { pos - (tp - WINDOW).max(0) } else { tp + WINDOW - pos };
                    if (off - WINDOW).abs() <= HALF {
                        acc.centre += 1;
                    }
                    if off < FLANK || off >= 2 * WINDOW + 1 - FLANK {
                        acc.edge += 1;
                    }
                }
            }
        }
    }
    Ok(cells)
}

fn merge_maps(mut a: HashMap<String, Acc>, b: HashMap<String, Acc>) -> Result<HashMap<String, Acc>> {
    for (k, v) in b {
        a.entry(k).or_default().merge(v);
    }
    Ok(a)
}

fn main() -> Result<()> {
    let a = Args::parse();
    if a.tss_feature != "gene" && a.tss_feature != "transcript" {
        bail!("--tss-feature must be gene or transcript, got {:?}", a.tss_feature);
    }
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;
    let frags = Path::new(&a.fragments);
    let peaks = a.peaks.as_deref().map(|p| read_peaks(Path::new(p))).transpose()?;
    let tss = a.tss.as_deref().map(|p| read_tss(Path::new(p), &a.tss_feature)).transpose()?;

    let contigs = tbx::Reader::from_path(frags)
        .with_context(|| format!("open {}", frags.display()))?
        .seqnames();
    let mut cells = contigs
        .par_iter()
        .map(|c| {
            scan_contig(
                frags,
                c,
                peaks.as_ref().and_then(|p| p.get(c)).map(|v| v.as_slice()),
                tss.as_ref().and_then(|t| t.get(c)),
            )
        })
        .try_reduce(HashMap::new, merge_maps)?;

    let mut names: Vec<String> = cells.keys().cloned().collect();
    names.sort_unstable();
    let mut out = BufWriter::new(File::create(&a.output).with_context(|| format!("create {}", a.output))?);
    write!(out, "barcode\tn_fragments\tmean_fragment_length\tmedian_fragment_length\tnucleosome_ratio")?;
    if peaks.is_some() {
        write!(out, "\tFRiP")?;
    }
    if tss.is_some() {
        write!(out, "\tTSS_enrichment")?;
    }
    writeln!(out)?;
    for name in names {
        let c = cells.get_mut(&name).expect("key from this map");
        let n = c.n as f64;
        let median = c.median();
        write!(out, "{name}\t{}\t{}\t{median}\t{}", c.n, c.sum_len as f64 / n, c.nucleosome_ratio())?;
        if peaks.is_some() {
            write!(out, "\t{}", c.in_peak as f64 / (2.0 * n))?;
        }
        if tss.is_some() {
            let width = (2 * HALF + 1) as f64;
            write!(out, "\t{}", (c.centre as f64 / width) / (c.edge as f64 / (2 * FLANK) as f64 + 0.1))?;
        }
        writeln!(out)?;
    }
    out.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn acc(lens: &[u64]) -> Acc {
        let mut a = Acc::default();
        for &l in lens {
            a.add_len(l);
        }
        a
    }

    #[test]
    fn median_spans_histogram_and_overflow() {
        assert_eq!(acc(&[10, 30, 20]).median(), 20.0);
        assert_eq!(acc(&[10, 20]).median(), 15.0);
        // even n whose two middle values straddle the HIST boundary
        assert_eq!(acc(&[5, 1023, 1024, 4000]).median(), 1023.5);
        assert_eq!(acc(&[1500, 3000, 2000]).median(), 2000.0);
    }

    #[test]
    fn merged_accumulators_give_same_median() {
        let mut a = acc(&[10, 2000]);
        a.merge(acc(&[30, 5, 4000]));
        assert_eq!(a.n, 5);
        assert_eq!(a.median(), 30.0);
    }

    #[test]
    fn nucleosome_ratio_bounds() {
        // 126 short, 127 and 167 in range, 168 out
        let a = acc(&[126, 127, 167, 168]);
        assert_eq!(a.nucleosome_ratio(), 2.0);
        // no short fragments: denominator clamps to 1
        assert_eq!(acc(&[150, 150]).nucleosome_ratio(), 2.0);
    }

    #[test]
    fn peak_membership_is_half_open_after_merge() {
        let p = [(100, 200), (300, 400)];
        assert!(in_peak(&p, 100) && in_peak(&p, 199) && in_peak(&p, 300));
        assert!(!in_peak(&p, 99) && !in_peak(&p, 200) && !in_peak(&p, 400));
    }
}
