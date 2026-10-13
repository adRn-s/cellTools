//! Feature-set loaders for scCountMatrix: peaks (`--peaks`, BED3+) and TSS windows (`--tss`, GTF).
//!
//! Both return the column names (`var` index) and, per contig, the features on that contig.
//! Column numbers are global and follow input order (peaks: file order; TSS: GTF `gene` order).
//! Peaks on contigs not in `--chrom-sizes` or in `--exclude-chr` are dropped with a count on stderr.
//! Rules: docs/SPEC.md, "scCountMatrix".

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

fn finish(names: Vec<String>, mut per_contig: Vec<Vec<Feature>>, dropped: usize, what: &str) -> Result<FeatureSet> {
    if dropped > 0 {
        eprintln!("note: {dropped} {what} dropped (contig not in --chrom-sizes or excluded)");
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

/// Read TSS windows from a GTF (`.gz` ok, multi-member gzip). Only `gene` records are used.
/// TSS = `start` for `+`, `end` for `-`. Window = `[tss - flank, tss + flank]` clipped to `[1, chrom length]`
/// (1-based inclusive). Column name = `gene_id`; `FeatureSet::extra` carries gene_name, chrom, tss, strand.
pub fn read_tss(path: &Path, contigs: &[(String, u64)], flank: u64) -> Result<FeatureSet> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let reader: Box<dyn Read> = if path.extension().is_some_and(|e| e == "gz") {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let ci = contig_index(contigs);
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
        if f[2] != "gene" {
            continue;
        }
        let Some(gene_id) = gtf_attr(f[8], "gene_id") else {
            bail!("{}:{lineno}: gene record without gene_id", path.display());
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
        per_contig[c].push(Feature { start1: lo, end: hi, col: names.len() as u32 });
        names.push(gene_id.to_string());
        extra.push(TssInfo {
            gene_name: gtf_attr(f[8], "gene_name").unwrap_or("").to_string(),
            chrom: f[0].to_string(),
            tss,
            strand: f[6].to_string(),
        });
    }
    let mut fs = finish(names, per_contig, dropped, "genes")?;
    fs.extra = extra;
    Ok(fs)
}
