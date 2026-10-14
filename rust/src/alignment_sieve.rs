//! scAlignmentSieve: barcode-aware filter/shift for scATAC-seq BAM.
//!
//! Uses hp crate's Alignmentfilters and covcalc::bam_pileup internally.

use anyhow::{Context, Result};
use hp::{filtering::{Alignmentfilters, BlacklistIndex}, covcalc, filehandler};
use rust_htslib::bam::{self, Format, Read as _};
use std::collections::{HashMap, HashSet};
use std::path::Path;

/// Configuration for scAlignmentSieve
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
    pub threads: usize,
}

/// Run the alignment sieve on a CB-tagged BAM
pub fn run_sieve(config: SieveConfig) -> Result<()> {
    // Load barcodes if provided
    let barcode_set = if let Some(path) = &config.barcodes {
        let content = std::fs::read_to_string(path)?;
        content.lines()
            .map(|s| s.split('\t').next().unwrap_or(s).trim().to_string())
            .collect::<HashSet<_>>()
    } else {
        HashSet::new()
    };

    // Load blacklist regions if provided
    let blacklist_regions = if let Some(path) = &config.blacklist {
        let chroms: HashMap<String, u32> = HashMap::new();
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
    let mut bam = bam::IndexedReader::from_path(&config.input_bam)
        .with_context(|| format!("Failed to open BAM: {}", config.input_bam))?;
    let header_view = bam.header();
    let header = rust_htslib::bam::Header::from_template(header_view);
    // Pre-fetch chromosome names to avoid borrow conflict
    let chrom_names: Vec<String> = header_view.target_names()
        .into_iter()
        .map(|n| String::from_utf8_lossy(n).into_owned())
        .collect();
    // Fetch first contig to start reading
    if !chrom_names.is_empty() {
        bam.fetch(&chrom_names[0]).with_context(|| format!("fetch first contig {}", chrom_names[0]))?;
    }
    
    // Open output BAM
    let mut out_bam = bam::Writer::from_path(&config.output_bam, &header, Format::Bam)
        .with_context(|| format!("Failed to create output BAM: {}", config.output_bam))?;

    // Process records
    let mut record = bam::Record::new();
    let mut kept = 0u64;
    let mut filtered = 0u64;
    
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

        // Apply manipulation (offset, extend, center)
        if filters.manipulate {
            manipulate_record(&mut record, &filters)?;
        }

        // Write to output
        out_bam.write(&record)?;
        kept += 1;
    }

    eprintln!("Kept: {}, Filtered: {}", kept, filtered);
    Ok(())
}

fn manipulate_record(record: &mut bam::Record, filters: &Alignmentfilters) -> Result<()> {
    // offset
    if filters.offset != (0, 0) {
        let pos = record.pos() as i64;
        let new_pos = pos + filters.offset.0 as i64;
        if new_pos >= 0 {
            record.set_pos(new_pos);
        }
    }
    
    // extend_reads / center_reads would need more complex logic
    // This is a minimal implementation - full parity with deepTools requires more work
    Ok(())
}