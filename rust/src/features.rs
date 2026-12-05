//! Feature-set loaders for cellCountMatrix-atac: peaks (`--peaks`, BED3+) and TSS windows (`--tss`, GTF or BED).
//!
//! Both return the column names (`var` index) and, per contig, the features on that contig.
//! Column numbers are global and follow input order (peaks: file order; TSS: GTF `gene` order or BED order).
//! Peaks/TSS on contigs not in `--chrom-sizes` or in `--exclude-chr` are dropped with a count on stderr.
//! Rules: SPEC.md in the internal docs repo, "cellCountMatrix-atac".

use crate::count::Feature;
use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

pub struct FeatureSet {
    /// Column names, one per feature, in column order.
    pub names: Vec<String>,
    /// Features per contig, index-aligned with the contig list; each sorted by `(start1, col)`.
    pub per_contig: Vec<Vec<Feature>>,
    /// Extra `var` columns, index-aligned with `names`. Only filled for `--tss`.
    pub extra: Vec<TssInfo>,
}

pub struct TssInfo {
    pub gene_name: String,
    pub chrom: String,
    /// 1-based GTF coordinate of the TSS.
    pub tss: u64,
    pub strand: String,
}

fn contig_index(contigs: &[(String, u64)]) -> HashMap<&str, usize> {
    contigs.iter().enumerate().map(|(i, (n, _))| (n.as_str(), i)).collect()
}

/// Stderr note for dropped records, with the total read as denominator.
fn dropped_note(dropped: usize, kept: usize, what: &str) -> Option<String> {
    (dropped > 0).then(|| {
        format!("note: {dropped} of {} {what} dropped (contig not in --chrom-sizes or excluded)", dropped + kept)
    })
}

fn finish(names: Vec<String>, mut per_contig: Vec<Vec<Feature>>, dropped: usize, what: &str) -> Result<FeatureSet> {
    if let Some(msg) = dropped_note(dropped, names.len(), what) {
        eprintln!("{msg}");
    }
    if names.is_empty() {
        bail!("no {what} left after filtering");
    }
    for v in &mut per_contig {
        v.sort_unstable_by_key(|f| (f.start1, f.col));
    }
    Ok(FeatureSet { names, per_contig, extra: Vec::new() })
}

/// Read a BED3+ peaks file. Lines starting `#`, `track` or `browser` and blank lines are skipped.
/// Name = `chrom:start-end` with the BED coordinates as written. The feature is `start1 = start + 1`
/// (1-based), `end` kept; an insertion at `p` is in the peak iff `start1 <= p <= end`.
pub fn read_peaks(path: &Path, contigs: &[(String, u64)]) -> Result<FeatureSet> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
    let ci = contig_index(contigs);
    let mut seen = HashSet::new();
    let mut names = Vec::new();
    let mut per_contig: Vec<Vec<Feature>> = (0..contigs.len()).map(|_| Vec::new()).collect();
    let mut dropped = 0usize;
    for (i, line) in text.lines().enumerate() {
        let lineno = i + 1;
        if line.trim().is_empty()
            || line.starts_with('#')
            || line.starts_with("track")
            || line.starts_with("browser")
        {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 3 {
            bail!("{}:{lineno}: BED needs at least 3 tab-separated columns", path.display());
        }
        let (chrom, s, e) = (f[0], f[1], f[2]);
        let start0: u64 = s.parse().with_context(|| format!("{}:{lineno}: bad start", path.display()))?;
        let end: u64 = e.parse().with_context(|| format!("{}:{lineno}: bad end", path.display()))?;
        if end < start0 {
            bail!("{}:{lineno}: end before start", path.display());
        }
        let name = format!("{chrom}:{s}-{e}");
        if !seen.insert(name.clone()) {
            bail!("{}:{lineno}: duplicate peak name {name}", path.display());
        }
        let Some(&c) = ci.get(chrom) else {
            dropped += 1;
            continue;
        };
        per_contig[c].push(Feature { start1: start0 + 1, end, col: names.len() as u32 });
        names.push(name);
    }
    finish(names, per_contig, dropped, "peaks")
}

/// Value of `key` in a GTF attribute column (`key "value"; key2 value2;`).
fn gtf_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    attrs.split(';').find_map(|kv| {
        let (k, v) = kv.trim().split_once(' ')?;
        (k == key).then(|| v.trim().trim_matches('"'))
    })
}

/// Read TSS windows from a GTF (`.gz` ok, multi-member gzip). Only `record_type` records are used
/// (`gene` or `transcript`). TSS = `start` for `+`, `end` for `-`. Window = `[tss - flank, tss + flank]`
/// clipped to `[1, chrom length]` (1-based inclusive). Column name = `gene_id`; `FeatureSet::extra`
/// carries gene_name, chrom, tss, strand.
pub fn read_tss(
    path: &Path,
    contigs: &[(String, u64)],
    flank: u64,
    record_type: &str,
) -> Result<FeatureSet> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let reader: Box<dyn Read> = if path.extension().is_some_and(|e| e == "gz") {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let ci = contig_index(contigs);
    let mut seen: HashSet<String> = HashSet::new();
    let mut names = Vec::new();
    let mut per_contig: Vec<Vec<Feature>> = (0..contigs.len()).map(|_| Vec::new()).collect();
    let mut dropped = 0usize;
    let mut extra = Vec::new();
    for (i, line) in BufReader::new(reader).lines().enumerate() {
        let lineno = i + 1;
        let line = line.with_context(|| format!("{}:{lineno}: read", path.display()))?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.splitn(9, '\t').collect();
        if f.len() < 9 {
            bail!("{}:{lineno}: GTF needs 9 tab-separated columns", path.display());
        }
        if f[2] != record_type {
            continue;
        }
        let id_key = if record_type == "transcript" { "transcript_id" } else { "gene_id" };
        let Some(gene_id) = gtf_attr(f[8], id_key) else {
            bail!("{}:{lineno}: {record_type} record without {id_key}", path.display());
        };
        let start: u64 = f[3].parse().with_context(|| format!("{}:{lineno}: bad start", path.display()))?;
        let end: u64 = f[4].parse().with_context(|| format!("{}:{lineno}: bad end", path.display()))?;
        let tss = match f[6] {
            "+" => start,
            "-" => end,
            s => bail!("{}:{lineno}: strand must be + or -, got {s:?}", path.display()),
        };
        let Some(&c) = ci.get(f[0]) else {
            dropped += 1;
            continue;
        };
        let len = contigs[c].1;
        let lo = tss.saturating_sub(flank).max(1);
        let hi = tss.saturating_add(flank).min(len);
        if lo > hi {
            dropped += 1;
            continue;
        }
        if !seen.insert(gene_id.to_string()) {
            bail!("{}:{lineno}: duplicate TSS name {gene_id}", path.display());
        }
        per_contig[c].push(Feature { start1: lo, end: hi, col: names.len() as u32 });
        names.push(gene_id.to_string());
        extra.push(TssInfo {
            gene_name: gtf_attr(f[8], "gene_name").unwrap_or("").to_string(),
            chrom: f[0].to_string(),
            tss,
            strand: f[6].to_string(),
        });
    }
    let mut fs = finish(names, per_contig, dropped, "TSS")?;
    fs.extra = extra;
    Ok(fs)
}

/// Read a TSS BED file (chrom, 0-based pos, optional strand, optional name).
/// Name = `chrom:pos`; strand defaults to `+`. Window = [pos - flank, pos + flank]
/// clipped to the chromosome. 1-based `start1 = max(1, pos + 1 - flank)`,
/// `end = pos + flank + 1`. Insertion at `p` is in the window iff `start1 <= p <= end`.
pub fn read_tss_bed(
    path: &Path,
    contigs: &[(String, u64)],
    flank: u64,
) -> Result<FeatureSet> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
    let ci = contig_index(contigs);
    let mut seen: HashSet<String> = HashSet::new();
    let mut names = Vec::new();
    let mut per_contig: Vec<Vec<Feature>> = (0..contigs.len()).map(|_| Vec::new()).collect();
    let mut extra = Vec::new();
    let mut dropped = 0usize;
    for (i, line) in text.lines().enumerate() {
        let lineno = i + 1;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 2 {
            bail!("{}:{lineno}: TSS BED needs at least 2 columns (chrom, pos)", path.display());
        }
        let chrom = f[0];
        let pos0: u64 = f[1].parse().with_context(|| format!("{}:{lineno}: bad pos", path.display()))?;
        let strand = if f.len() >= 3 && f[2] == "-" { "-" } else { "+" };
        let name = if f.len() >= 4 { f[3].to_string() } else { format!("{chrom}:{pos0}") };
        if !seen.insert(name.clone()) {
            bail!("{}:{lineno}: duplicate TSS name {name}", path.display());
        }
        let Some(&idx) = ci.get(chrom) else {
            dropped += 1;
            continue;
        };
        let len = contigs[idx].1;
        let lo = pos0.saturating_sub(flank);
        let hi = (pos0 + flank + 1).min(len);
        if lo >= hi {
            dropped += 1;
            continue;
        }
        let col = names.len() as u32;
        names.push(name);
        per_contig[idx].push(Feature { start1: lo + 1, end: hi, col });
        extra.push(TssInfo {
            gene_name: String::new(),
            chrom: chrom.to_string(),
            tss: pos0 + 1,
            strand: strand.to_string(),
        });
    }
    let mut fs = finish(names, per_contig, dropped, "TSS")?;
    fs.extra = extra;
    Ok(fs)
}

/// Read TSS from either a GTF or a BED file, selecting by extension.
/// GTF: uses `record_type` records (`gene` or `transcript`).
/// BED: columns = chrom, 0-based pos, optional strand, optional name. Name defaults to `chrom:pos`.
pub fn read_tss_auto(
    path: &Path,
    contigs: &[(String, u64)],
    flank: u64,
    record_type: &str,
) -> Result<FeatureSet> {
    if path.extension().and_then(|s| s.to_str()).map(|e| e.to_lowercase()).as_deref() == Some("bed") {
        read_tss_bed(path, contigs, flank)
    } else {
        read_tss(path, contigs, flank, record_type)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn tmp(name: &str, body: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("features_test_{}_{name}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join(name);
        let mut f = std::fs::File::create(&p).unwrap();
        f.write_all(body.as_bytes()).unwrap();
        p
    }

    fn contigs() -> Vec<(String, u64)> {
        vec![("chr1".to_string(), 1000)]
    }

    #[test]
    fn dropped_note_reports_dropped_of_total() {
        assert_eq!(
            dropped_note(79, 371_262, "peaks").unwrap(),
            "note: 79 of 371341 peaks dropped (contig not in --chrom-sizes or excluded)"
        );
        assert_eq!(dropped_note(0, 10, "peaks"), None);
    }

    #[test]
    fn peaks_on_unknown_contigs_are_dropped_and_not_named() {
        let p = tmp("mixed.bed", "chr1\t10\t20\nchrUn_x\t5\t9\nchrUn_x\t30\t40\nchr1\t50\t60\n");
        let fs = read_peaks(&p, &contigs()).unwrap();
        assert_eq!(fs.names, vec!["chr1:10-20".to_string(), "chr1:50-60".to_string()]);
    }

    #[test]
    fn gtf_tss_flank_zero_keeps_one_bp_window() {
        let gtf = "chr1\tsrc\tgene\t101\t200\t.\t+\t.\tgene_id \"G1\";\n";
        let p = tmp("flank0.gtf", gtf);
        let fs = read_tss(&p, &contigs(), 0, "gene").unwrap();
        assert_eq!(fs.names, vec!["G1".to_string()]);
        assert_eq!((fs.per_contig[0][0].start1, fs.per_contig[0][0].end), (101, 101));
    }

    #[test]
    fn gtf_duplicate_gene_id_is_rejected() {
        let gtf = "chr1\tsrc\tgene\t101\t200\t.\t+\t.\tgene_id \"G1\";\n\
                   chr1\tsrc\tgene\t301\t400\t.\t+\t.\tgene_id \"G1\";\n";
        let p = tmp("dup.gtf", gtf);
        let err = read_tss(&p, &contigs(), 0, "gene").err().expect("duplicate must fail");
        assert!(err.to_string().contains("duplicate TSS name G1"), "{err}");
    }

    #[test]
    fn bed_tss_duplicate_name_is_rejected() {
        let bed = "chr1\t100\t+\tTSS1\nchr1\t300\t+\tTSS1\n";
        let p = tmp("dup.bed", bed);
        let err = read_tss_bed(&p, &contigs(), 0).err().expect("duplicate must fail");
        assert!(err.to_string().contains("duplicate TSS name TSS1"), "{err}");
    }

    #[test]
    fn bed_tss_flank_zero_keeps_one_bp_window() {
        let bed = "chr1\t100\t+\tTSS1\n";
        let p = tmp("flank0.bed", bed);
        let fs = read_tss_bed(&p, &contigs(), 0).unwrap();
        assert_eq!(fs.names, vec!["TSS1".to_string()]);
        assert_eq!((fs.per_contig[0][0].start1, fs.per_contig[0][0].end), (101, 101));
    }
}