//! scAlignmentSieve: barcode-aware filter/shift for scATAC-seq BAM

mod alignment_sieve;

use anyhow::Result;
use clap::Parser;
use alignment_sieve::{run_sieve, SieveConfig};

#[derive(Parser, Debug)]
#[command(name = "scAlignmentSieve-rs", version, about = "Barcode-aware filter/shift for scATAC-seq BAM (uses hp core)")]
struct Args {
    /// Input BAM (coordinate-sorted, with CB tag)
    #[arg(short, long)]
    input: String,
    /// Output BAM
    #[arg(short, long)]
    output: String,
    /// Barcode whitelist (one per line)
    #[arg(long)]
    barcodes: Option<String>,
    /// Blacklist BED
    #[arg(long)]
    blacklist: Option<String>,
    /// Minimum MAPQ
    #[arg(long)]
    min_mapq: Option<u8>,
    /// SAM flag include (e.g., 0x2 for proper pair)
    #[arg(long)]
    sam_flag_include: Option<u16>,
    /// SAM flag exclude (e.g., 0x400 for duplicate)
    #[arg(long)]
    sam_flag_exclude: Option<u16>,
    /// Minimum fragment length
    #[arg(long)]
    min_frag_len: Option<u32>,
    /// Maximum fragment length
    #[arg(long)]
    max_frag_len: Option<u32>,
    /// Tn5 offset as "plus,minus" (e.g., "4,-5")
    #[arg(long)]
    offset: Option<String>,
    /// Extend reads to fragment length
    #[arg(long)]
    extend_reads: bool,
    /// Extend reads to fixed length
    #[arg(long)]
    extend_reads_len: Option<u32>,
    /// Center reads
    #[arg(long)]
    center_reads: bool,
    /// Threads: one shared htslib pool for the BAM reader and writer
    #[arg(short = 'p', long, default_value_t = 4)]
    threads: u32,
}

fn main() -> Result<()> {
    let args = Args::parse();
    let offset = args.offset.as_ref().and_then(|s| {
        let parts: Vec<&str> = s.split(',').collect();
        if parts.len() == 2 {
            Some((parts[0].parse().ok()?, parts[1].parse().ok()?))
        } else {
            None
        }
    });
    
    let config = SieveConfig {
        input_bam: args.input,
        output_bam: args.output,
        barcodes: args.barcodes,
        blacklist: args.blacklist,
        min_mapq: args.min_mapq,
        sam_flag_include: args.sam_flag_include,
        sam_flag_exclude: args.sam_flag_exclude,
        min_frag_len: args.min_frag_len,
        max_frag_len: args.max_frag_len,
        offset,
        extend_reads: if args.extend_reads { Some(true) } else { None },
        extend_reads_len: args.extend_reads_len,
        center_reads: if args.center_reads { Some(true) } else { None },
        threads: args.threads.max(1),
    };
    
    run_sieve(config)
}
