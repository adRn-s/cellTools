//! cellAlignmentSieve-atac: barcode-aware filter/shift for scATAC-seq BAM.
//!
//! Uses hp crate's Alignmentfilters and covcalc::bam_pileup internally.

use anyhow::{Context, Result};
use hp::{filtering::Alignmentfilters, filehandler};
use rust_htslib::bam::{self, Format, Read as _};
use rust_htslib::tpool::ThreadPool;
use std::collections::{HashMap, HashSet};
use celltools_graph::verbosity::{Level, Verbosity};

/// Configuration for cellAlignmentSieve-atac
pub struct SieveConfig {
    pub input_bam: String,
    pub output_bam: String,
    pub barcodes: Option<String>,  // whitelist file, one per line
    pub blacklist: Option<String>, // BED file
    pub min_mapq: Option<u8>,
    pub sam_flag_include: Option<u16>,
    pub sam_flag_exclude: Option<u16>,
    pub min_frag_len: Option<u32>,
    pub max_frag_len: Option<u32>,
    pub offset: Option<(i32, i32)>, // Tn5 offset
    pub extend_reads: Option<bool>,
    pub extend_reads_len: Option<u32>,
    pub center_reads: Option<bool>,
    pub threads: u32,
    pub verbose: u8,
}

/// Run the alignment sieve on a CB-tagged BAM
pub fn run_sieve(config: SieveConfig) -> Result<()> {
    let v = Verbosity::new("cellAlignmentSieve-atac", config.verbose);
    if v.enabled(Level::High) {
        v.high(format_args!("input {}: {} bytes", config.input_bam, std::fs::metadata(&config.input_bam)?.len()));
    }
    // Load barcodes if provided
    let barcode_set = if let Some(path) = &config.barcodes {
        let content = std::fs::read_to_string(path)?;
        content.lines()
            .map(|s| s.split('\t').next().unwrap_or(s).trim().to_string())
            .collect::<HashSet<_>>()
    } else {
        HashSet::new()
    };
    if !barcode_set.is_empty() {
        v.medium(format_args!("{} barcodes in whitelist", barcode_set.len()));
    }

    // Load blacklist regions if provided
    let blacklist_regions = if let Some(path) = &config.blacklist {
        let chroms: HashMap<String, u32> = {
            let hdr = bam::Reader::from_path(&config.input_bam)
                .with_context(|| format!("Failed to open BAM: {}", config.input_bam))?;
            let v = hdr.header();
            v.target_names().iter().enumerate()
                .map(|(t, n)| (String::from_utf8_lossy(n).into_owned(), v.target_len(t as u32).unwrap_or(0) as u32))
                .collect()
        };
        let (regions, _meta) = filehandler::read_bedfile(&path, false, &chroms);
        Some(regions)
    } else {
        None
    };

    // Build Alignmentfilters
    let filters = Alignmentfilters::new(
        blacklist_regions,
        config.min_mapq,
        config.sam_flag_include,
        config.sam_flag_exclude,
        config.min_frag_len,
        config.max_frag_len,
        None, // mnase
        config.offset,
        None, // filterrnastrand
        config.extend_reads,
        config.extend_reads_len,
        config.center_reads,
    );

    // Open input BAM
    let pool = ThreadPool::new(config.threads)?;
    let mut bam = bam::Reader::from_path(&config.input_bam)
        .with_context(|| format!("Failed to open BAM: {}", config.input_bam))?;
    bam.set_thread_pool(&pool)?;
    let header_view = bam.header();
    let header = rust_htslib::bam::Header::from_template(header_view);
    // Pre-fetch chromosome names to avoid borrow conflict
    let chrom_names: Vec<String> = header_view.target_names()
        .into_iter()
        .map(|n| String::from_utf8_lossy(n).into_owned())
        .collect();
    // Open output BAM
    let mut out_bam = bam::Writer::from_path(&config.output_bam, &header, Format::Bam)
        .with_context(|| format!("Failed to create output BAM: {}", config.output_bam))?;
    out_bam.set_thread_pool(&pool)?;

    // Process records
    let mut record = bam::Record::new();
    let mut kept = 0u64;
    let mut filtered = 0u64;
    let n_targets = bam.header().target_count();
    let chrom_sizes: Vec<u64> = (0..n_targets).map(|t| bam.header().target_len(t).unwrap_or(0)).collect();
    // offset/extension/centering move POS; buffer one chromosome and sort it before writing
    let reorder = config.offset.is_some()
        || config.extend_reads == Some(true)
        || config.extend_reads_len.is_some()
        || config.center_reads == Some(true);
    v.medium(format_args!("{n_targets} chromosomes, reorder by POS: {reorder}"));
    let mut pending: Vec<bam::Record> = Vec::new();
    let mut pending_tid = -1i32;
    
    while let Some(r) = bam.read(&mut record) {
        r.with_context(|| "BAM read error")?;
        
        // Check barcode tag
        if !barcode_set.is_empty() {
            if let Ok(bam::record::Aux::String(s)) = record.aux(b"CB") {
                let cb_str = s.to_string();
                if !barcode_set.contains(&cb_str) {
                    filtered += 1;
                    continue;
                }
            } else {
                filtered += 1;
                continue;
            }
        }

        // Get chromosome name
        let tid = record.tid();
        let chrom = if tid >= 0 && (tid as usize) < chrom_names.len() {
            &chrom_names[tid as usize]
        } else {
            "unknown"
        };

        // Apply filters
        if filters.filter_record(&record, chrom) {
            filtered += 1;
            continue;
        }

        // Apply Tn5 offset (plus, minus) as ATAC-style 4-value shift
        let shifted: Option<bam::Record> = match config.offset {
            Some((plus, minus)) => {
                let shift = [plus, -minus, minus, -plus];
                let chrom_len = chrom_sizes.get(tid as usize).copied().unwrap_or(0);
                match hp::alignmentsieve::apply_shift(&record, &shift, chrom_len, &[*b"CB"]) {
                    Ok(s) => Some(s),
                    Err(_) => {
                        filtered += 1;
                        continue;
                    }
                }
            }
            None => None,
        };

        // Extension / centering: relocate POS only. CIGAR becomes M=read_len; mpos/tlen are not
        // updated. Reads whose mate is unmapped or on another contig are left in place.
        let extend = config.extend_reads == Some(true) || config.extend_reads_len.is_some();
        let centered = config.center_reads == Some(true);
        let mate_local = !record.is_paired()
            || (!record.is_unmapped() && !record.is_mate_unmapped() && record.mtid() == record.tid());
        let windowed: Option<bam::Record> = if (extend || centered) && mate_local {
            let base = shifted.as_ref().unwrap_or(&record);
            // Read length comes from the original record: apply_shift drops SEQ, so base.seq_len() is 0.
            let read_len = record.seq_len() as u32;
            let ext_len = config.extend_reads_len.unwrap_or(read_len);
            match fragment_window(base, ext_len) {
                Some((fs, fe)) if fe > fs => {
                    let start = if centered {
                        fs + (fe - fs) / 2 - read_len as i64 / 2
                    } else {
                        fs
                    };
                    Some(with_position(base, start.max(0), read_len))
                }
                _ => {
                    filtered += 1;
                    continue;
                }
            }
        } else {
            None
        };

        let final_rec = windowed.as_ref().or(shifted.as_ref()).unwrap_or(&record);
        if reorder {
            if tid != pending_tid {
                flush_sorted(&mut pending, &mut out_bam)?;
                pending_tid = tid;
            }
            pending.push(final_rec.clone());
        } else {
            out_bam.write(final_rec)?;
        }
        kept += 1;
    }
    flush_sorted(&mut pending, &mut out_bam)?;
    v.lap("filter and write");

    eprintln!("Kept: {}, Filtered: {}", kept, filtered);
    Ok(())
}

/// Write buffered records of one chromosome in POS order (stable). Unplaced reads keep input order.
fn flush_sorted(pending: &mut Vec<bam::Record>, out: &mut bam::Writer) -> Result<()> {
    if pending.first().is_some_and(|r| r.tid() >= 0) {
        pending.sort_by_key(|r| r.pos());
    }
    for r in pending.drain(..) {
        out.write(&r)?;
    }
    Ok(())
}

/// Fragment interval [start, end) from the record's coordinates. Paired forward: start to
/// start+|tlen|. Paired reverse: mate start to alignment end. Single-end: `ext_len` from the
/// 5' end.
fn fragment_window(record: &bam::Record, ext_len: u32) -> Option<(i64, i64)> {
    let start = record.pos();
    let end = record.cigar().end_pos();
    if record.is_paired() {
        if record.is_reverse() {
            Some((record.mpos(), end))
        } else {
            Some((start, start + record.insert_size().abs()))
        }
    } else {
        let len = i64::from(ext_len);
        if record.is_reverse() {
            Some((end - len, end))
        } else {
            Some((start, start + len))
        }
    }
}

/// Copy of `record` with CIGAR M=`read_len` at `new_start`; SEQ, QUAL and tags unchanged.
fn with_position(record: &bam::Record, new_start: i64, read_len: u32) -> bam::Record {
    let mut out = record.clone();
    let cigar = bam::record::CigarString(vec![bam::record::Cigar::Match(read_len)]);
    out.set(record.qname(), Some(&cigar), &record.seq().as_bytes(), record.qual());
    out.set_pos(new_start);
    out
}

#[cfg(test)]
mod fragment_window_tests {
    use super::*;

    fn rec(paired: bool, rev: bool, pos: i64, tlen: i64, mpos: i64) -> bam::Record {
        let mut r = bam::Record::new();
        let cigar = bam::record::CigarString(vec![bam::record::Cigar::Match(50)]);
        let seq = vec![b'A'; 50];
        let qual = vec![30u8; 50];
        r.set(b"q", Some(&cigar), &seq, &qual);
        r.set_pos(pos);
        r.set_tid(0);
        let mut flags = 0u16;
        if paired { flags |= 0x1; }
        if rev { flags |= 0x10; }
        r.set_flags(flags);
        r.set_insert_size(tlen);
        r.set_mpos(mpos);
        r
    }

    #[test]
    fn se_forward_window_starts_at_pos() {
        let r = rec(false, false, 1000, 0, -1);
        assert_eq!(fragment_window(&r, 200), Some((1000, 1200)));
    }

    #[test]
    fn se_reverse_window_ends_at_align_end() {
        let r = rec(false, true, 1000, 0, -1);
        assert_eq!(fragment_window(&r, 200), Some((850, 1050)));
        assert_eq!(fragment_window(&r, 50), Some((1000, 1050)));
    }

    #[test]
    fn pe_forward_window_uses_abs_tlen() {
        let r = rec(true, false, 1000, 300, 1250);
        assert_eq!(fragment_window(&r, 50), Some((1000, 1300)));
    }

    #[test]
    fn pe_reverse_window_starts_at_mate() {
        let r = rec(true, true, 1250, -300, 1000);
        assert_eq!(fragment_window(&r, 50), Some((1000, 1300)));
    }
}
