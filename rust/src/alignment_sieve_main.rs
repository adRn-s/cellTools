//! cellAlignmentSieve-atac: barcode-aware filter/shift for scATAC-seq BAM

mod alignment_sieve;

use anyhow::Result;
use clap::Parser;
use alignment_sieve::{run_sieve, SieveConfig};
use celltools_graph::verbosity::VerbosityArg;

#[derive(Parser, Debug)]
#[command(name = "cellAlignmentSieve-atac-rs", version, about = "Barcode-aware filter/shift for scATAC-seq BAM (uses hp core)")]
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
    /// SAM flag include, decimal or 0x hex (e.g., 0x2 for proper pair)
    #[arg(long, value_parser = parse_flag)]
    sam_flag_include: Option<u16>,
    /// SAM flag exclude, decimal or 0x hex (e.g., 0x400 for duplicate)
    #[arg(long, value_parser = parse_flag)]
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
    /// Relocate reads to the fragment start: POS only; CIGAR becomes M=read_len; mpos/tlen/MAPQ
    /// unchanged. Reads whose mate is unmapped or on another contig are not moved.
    #[arg(long)]
    extend_reads: bool,
    /// Like --extend-reads, but single-end reads use this fixed window length (paired reads use the
    /// fragment length regardless).
    #[arg(long)]
    extend_reads_len: Option<u32>,
    /// Relocate reads to the fragment centre; same CIGAR/mate handling as --extend-reads.
    #[arg(long)]
    center_reads: bool,
    /// Threads: one shared htslib pool for the BAM reader and writer
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: u32,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn parse_flag(s: &str) -> Result<u16, String> {
    match s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")) {
        Some(h) => u16::from_str_radix(h, 16),
        None => s.parse(),
    }
    .map_err(|e| format!("{e}: expected decimal or 0x hex SAM flag (0-65535)"))
}

fn main() -> Result<()> {
    let args = Args::parse();
    let offset = match args.offset.as_ref() {
        None => None,
        Some(s) => {
            let parts: Vec<&str> = s.split(',').collect();
            let parsed = match parts.as_slice() {
                [a, b] => a.trim().parse::<i32>().ok().zip(b.trim().parse::<i32>().ok()),
                _ => None,
            };
            Some(parsed.ok_or_else(|| anyhow::anyhow!("--offset {s:?}: expected \"plus,minus\" as two integers, e.g. \"4,-5\""))?)
        }
    };
    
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
        verbose: args.verbose.count,
    };
    
    run_sieve(config)
}
