//! cellQC-atac: per-cell QC metrics and the pass/fail gate from a tabix-indexed 10x fragments file, written as a TSV.
//!
//! One pass per contig (contigs run in parallel). Per barcode: fragment count, mean/median fragment
//! length, nucleosome ratio, and optionally FRiP and TSS enrichment. FRiP and TSS enrichment follow
//! SnapATAC2 v2.10.0 (`snapatac2-core/src/preprocessing/qc.rs`); rules in SPEC.md (internal docs repo), "cellQC".
//! Both fragment ends are Tn5 insertions (0-based `start` and `end - 1`); the `count` column is ignored.
//!
//! The last column, `pass_qc`, is the gate `n_fragments >= --min-fragments` and (with `--tss`)
//! `TSS_enrichment >= --min-tsse`; cellSpectral-atac reads it. Nothing is filtered here. `auto` thresholds are a MAD
//! bound over the rows written, so give `--barcodes` (the cells of the count matrix) or the empty droplets
//! of the fragments file set the bound.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};
use celltools_graph::decisions::Decisions;
use celltools_graph::metrics::{gate_log_count_threshold, gate_log_threshold};
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use clap::Parser;
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rust_htslib::tbx::{self, Read};

/// TSS profile: promoter = `[tss - WINDOW, tss + WINDOW]`, centre = `2 * HALF + 1` bases at the TSS,
/// flank = outer `FLANK` bases on each side.
const WINDOW: i64 = 2000;
const FLANK: i64 = 100;
const HALF: i64 = 5;

#[derive(Parser, Debug)]
#[command(
    name = "cellQC-atac",
    version,
    about = "Per-cell QC metrics (fragment stats, FRiP, TSS enrichment) and pass/fail gate from a 10x fragments.tsv.gz"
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
    #[arg(short = 'p', long, default_value_t = 16, help = "threads")]
    threads: usize,
    #[arg(long, help = "barcodes to report, one per line (.gz ok), e.g. the cells of the count matrix. Each gets a row in this order, all zeros when it has no fragment. Default: every barcode of the fragments file")]
    barcodes: Option<String>,
    /// Cell gate: n_fragments >= this. "auto" derives it from the data (MAD lower bound on log1p n_fragments, k=3).
    /// "droplet": barcode-rank knee (steepest drop of the log-log rank curve), for a fragments file with its empty droplets (no --barcodes).
    #[arg(long, default_value = "1000")]
    min_fragments: String,
    /// Cell gate: TSS_enrichment >= this, only with --tss (default 5). "auto": MAD lower bound on log1p TSS_enrichment.
    #[arg(long)]
    min_tsse: Option<String>,
    #[command(flatten)]
    verbose: VerbosityArg,
}

/// Per-barcode accumulator.
#[derive(Default)]
struct Acc {
    n: u64,
    sum_len: u64,
    in_peak: u64,
    centre: u64,
    edge: u64,
    lens: Vec<u32>,
}

impl Acc {
    fn add_len(&mut self, len: u64) {
        self.n += 1;
        self.sum_len += len;
        self.lens.push(len as u32);
    }

    fn merge(&mut self, o: Acc) {
        self.n += o.n;
        self.sum_len += o.sum_len;
        self.in_peak += o.in_peak;
        self.centre += o.centre;
        self.edge += o.edge;
        if self.lens.is_empty() {
            self.lens = o.lens;
        } else {
            self.lens.extend(o.lens);
        }
    }

    fn median(&mut self) -> f64 {
        let h = self.lens.len() / 2;
        let (below, &mut mid, _) = self.lens.select_nth_unstable(h);
        if self.n % 2 == 1 {
            mid as f64
        } else {
            let lo = *below.iter().max().expect("even n >= 2");
            (lo as f64 + mid as f64) / 2.0
        }
    }

    /// `sum(127 <= l <= 167) / max(1, sum(l < 127))`
    fn nucleosome_ratio(&self) -> f64 {
        let short = self.lens.iter().filter(|&&l| l < 127).count() as u64;
        let nuc = self.lens.iter().filter(|&&l| (127..=167).contains(&l)).count() as u64;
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
    keep: Option<&HashSet<String>>,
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
        if keep.is_some_and(|k| !k.contains(bc)) {
            continue;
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
    let v = Verbosity::new("cellQC-atac", a.verbose.count);
    if v.enabled(Level::High) {
        v.high(format_args!("fragments {}: {} bytes", a.fragments, std::fs::metadata(&a.fragments)?.len()));
    }
    if a.tss_feature != "gene" && a.tss_feature != "transcript" {
        bail!("--tss-feature must be gene or transcript, got {:?}", a.tss_feature);
    }
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;
    let frags = Path::new(&a.fragments);
    let peaks = a.peaks.as_deref().map(|p| read_peaks(Path::new(p))).transpose()?;
    let tss = a.tss.as_deref().map(|p| read_tss(Path::new(p), &a.tss_feature)).transpose()?;
    v.lap("read peaks and TSS");

    if a.min_tsse.is_some() && tss.is_none() {
        bail!("--min-tsse needs --tss (TSS enrichment is not computed without it)");
    }
    // Barcode whitelist in file order (duplicates dropped); None = every barcode of the fragments file.
    let order: Option<Vec<String>> = match a.barcodes.as_deref() {
        Some(p) => {
            let mut seen = HashSet::new();
            let mut v = Vec::new();
            for line in open_text(Path::new(p))?.lines() {
                let b = line?.trim().to_string();
                if !b.is_empty() && seen.insert(b.clone()) {
                    v.push(b);
                }
            }
            if v.is_empty() {
                bail!("--barcodes {p}: no barcodes");
            }
            Some(v)
        }
        None => None,
    };
    let keep: Option<HashSet<String>> = order.as_ref().map(|v| v.iter().cloned().collect());

    let contigs = tbx::Reader::from_path(frags)
        .with_context(|| format!("open {}", frags.display()))?
        .seqnames();
    v.high(format_args!("{} contigs", contigs.len()));
    let mut cells = contigs
        .par_iter()
        .map(|c| {
            scan_contig(
                frags,
                c,
                peaks.as_ref().and_then(|p| p.get(c)).map(|v| v.as_slice()),
                tss.as_ref().and_then(|t| t.get(c)),
                keep.as_ref(),
            )
        })
        .try_reduce(HashMap::new, merge_maps)?;
    v.medium(format_args!("{} barcodes with fragments", cells.len()));
    v.lap("scan fragments");

    let names: Vec<String> = match order {
        Some(v) => v,
        None => {
            let mut v: Vec<String> = cells.keys().cloned().collect();
            v.sort_unstable();
            v
        }
    };
    let width = (2 * HALF + 1) as f64;
    let mut lines: Vec<String> = Vec::with_capacity(names.len());
    let mut n_frag: Vec<f64> = Vec::with_capacity(names.len());
    let mut tsse: Vec<f64> = Vec::new();
    for name in &names {
        let c = cells.entry(name.clone()).or_default();
        n_frag.push(c.n as f64);
        if c.n == 0 {
            // Whitelisted barcode without a fragment: all metrics 0.
            let mut line = format!("{name}\t0\t0\t0\t0");
            if peaks.is_some() {
                line.push_str("\t0");
            }
            if tss.is_some() {
                line.push_str("\t0");
                tsse.push(0.0);
            }
            lines.push(line);
            continue;
        }
        let n = c.n as f64;
        let median = c.median();
        let mut line = format!("{name}\t{}\t{}\t{median}\t{}", c.n, c.sum_len as f64 / n, c.nucleosome_ratio());
        if peaks.is_some() {
            line.push_str(&format!("\t{}", c.in_peak as f64 / (2.0 * n)));
        }
        if tss.is_some() {
            let t = (c.centre as f64 / width) / (c.edge as f64 / (2 * FLANK) as f64 + 0.1);
            line.push_str(&format!("\t{t}"));
            tsse.push(t);
        }
        lines.push(line);
    }

    // Gate in log1p space: "auto" is the MAD lower bound over the rows written.
    let log_nf: Vec<f64> = n_frag.iter().map(|&x| x.max(0.0).ln_1p()).collect();
    let min_nf = gate_log_count_threshold(&a.min_fragments, "--min-fragments", &log_nf, "cellQC-atac", "n_fragments", 1)?;
    let tsse_gate: Option<(Vec<f64>, f64)> = if tss.is_some() {
        let log_t: Vec<f64> = tsse.iter().map(|&x| x.max(0.0).ln_1p()).collect();
        let t = gate_log_threshold(a.min_tsse.as_deref().unwrap_or("5"), "--min-tsse", &log_t, "cellQC-atac", "TSS_enrichment", 2)?;
        Some((log_t, t))
    } else {
        None
    };
    let pass: Vec<bool> = (0..names.len())
        .map(|i| log_nf[i] >= min_nf && tsse_gate.as_ref().is_none_or(|(l, t)| l[i] >= *t))
        .collect();
    v.medium(format_args!("n_fragments gate {:.1}", min_nf.exp_m1()));
    if let Some((_, t)) = &tsse_gate {
        v.medium(format_args!("TSS_enrichment gate {:.2}", t.exp_m1()));
    }
    v.lap("gates");

    let mut out = BufWriter::new(File::create(&a.output).with_context(|| format!("create {}", a.output))?);
    write!(out, "barcode\tn_fragments\tmean_fragment_length\tmedian_fragment_length\tnucleosome_ratio")?;
    if peaks.is_some() {
        write!(out, "\tFRiP")?;
    }
    if tss.is_some() {
        write!(out, "\tTSS_enrichment")?;
    }
    writeln!(out, "\tpass_qc")?;
    for (line, p) in lines.iter().zip(&pass) {
        writeln!(out, "{line}\t{p}")?;
    }
    out.flush()?;
    v.lap("write output");
    let mut dec = Decisions::new("cellQC-atac", "qc");
    dec.count("n_cells", names.len());
    dec.resolve("min_fragments", min_nf.exp_m1(),
        match a.min_fragments.as_str() {
            "auto" => "auto: MAD lower bound (k=3) on log1p n_fragments over the rows written",
            "droplet" => "droplet: barcode-rank knee (steepest drop of the log-log rank curve)",
            _ => "given",
        });
    if let Some((_, t)) = &tsse_gate {
        dec.resolve("min_tsse", t.exp_m1(),
            if a.min_tsse.as_deref().unwrap_or("5") == "auto" { "auto: MAD lower bound (k=3) on log1p TSS_enrichment" } else { "given" });
    }
    let mut hist = vec![0u64; 101];  // fragment lengths in 10 bp bins below 1000; the last bin holds 1000 and longer
    for c in cells.values() {
        for &l in &c.lens {
            hist[(l as usize / 10).min(100)] += 1;
        }
    }
    dec.diagnostic("fragment_length_hist", hist);
    let n_pass = pass.iter().filter(|&&p| p).count();
    eprintln!("cellQC-atac: {n_pass} of {} cells pass (min_fragments={:.1})", names.len(), min_nf.exp_m1());
    dec.count("n_pass", n_pass);
    dec.write(Path::new(&a.output))?;
    if n_pass == 0 {
        eprintln!("cellQC-atac: no cells pass QC");
        std::process::exit(2);
    }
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
    fn median_of_mixed_lengths() {
        assert_eq!(acc(&[10, 30, 20]).median(), 20.0);
        assert_eq!(acc(&[10, 20]).median(), 15.0);
        // even n straddling the 1024 bp mark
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
