//! scQC-rna-rs: per-cell RNA QC from a 10x h5, written as a TSV (barcode, metrics, pass_qc).
//!
//! Filters nothing: scRNA-rs reads `pass_qc` from this table (`--qc`), so the thresholds are settled here
//! and an edited or externally made table with the same columns works too.

use anyhow::{Context, Result};
use celltools_graph::metrics::mad_lower_bound;
use celltools_graph::rna_core::read_gex;
use clap::Parser;
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "scQC-rna", about = "Per-cell RNA QC (total counts, genes, % mito) and pass/fail gate from a 10x h5")]
struct Args {
    #[arg(short, long, help = "10x filtered_feature_bc_matrix.h5")]
    input: PathBuf,
    #[arg(short, long, help = "output QC table (TSV), the --qc input of scRNA")]
    output: PathBuf,
    /// Cell gate: n_genes >= this. "auto" derives it from the data
    /// (MAD lower bound on log1p n_genes, k=3).
    #[arg(long, default_value = "200")]
    min_genes: String,
    /// Cell gate: pct_mt < this. Numeric only (no `auto`: pct_mt is near zero in nuclei).
    #[arg(long, default_value_t = 20.0)]
    max_pct_mt: f64,
    #[arg(long, default_value = "MT-")]
    mt_prefix: String,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scQC-rna: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let m = read_gex(&a.input)?;
    let is_mt: Vec<bool> = m.gene_names.iter().map(|g| g.starts_with(&a.mt_prefix)).collect();
    if !is_mt.iter().any(|&x| x) {
        eprintln!("scQC-rna: warning: --mt-prefix '{}' matches no genes (match is case-sensitive; mouse uses 'mt-')", a.mt_prefix);
    }
    let n = m.counts.nrows();
    let mut total = vec![0f64; n];
    let mut n_genes = vec![0usize; n];
    let mut mt_sum = vec![0f64; n];
    for (c, row) in m.counts.row_iter().enumerate() {
        for (&g, &v) in row.col_indices().iter().zip(row.values()) {
            total[c] += v as f64;
            n_genes[c] += 1;
            if is_mt[g] {
                mt_sum[c] += v as f64;
            }
        }
    }
    let pct_mt: Vec<f64> = (0..n).map(|c| if total[c] > 0.0 { 100.0 * mt_sum[c] / total[c] } else { 0.0 }).collect();

    let log_ng: Vec<f64> = n_genes.iter().map(|&g| (g as f64).ln_1p()).collect();
    // Gate on log1p n_genes: "auto" is the MAD lower bound (no round-trip, no clamp needed).
    let log_min_genes = if a.min_genes == "auto" {
        let t = mad_lower_bound(&log_ng, 3.0);
        eprintln!("scQC-rna: auto min_genes = {:.1} (MAD lower bound on log1p n_genes)", t.exp_m1().max(0.0));
        t
    } else {
        a.min_genes.parse::<f64>().with_context(|| format!("invalid --min-genes '{}' (number or 'auto')", a.min_genes))?.max(0.0).ln_1p()
    };
    let pass: Vec<bool> = (0..n).map(|c| log_ng[c] >= log_min_genes && pct_mt[c] < a.max_pct_mt).collect();

    let mut f = std::io::BufWriter::new(std::fs::File::create(&a.output).with_context(|| a.output.display().to_string())?);
    writeln!(f, "barcode\ttotal_counts\tn_genes_by_counts\tpct_counts_mt\tpass_qc")?;
    for i in 0..n {
        writeln!(f, "{}\t{}\t{}\t{}\t{}", m.barcodes[i], total[i], n_genes[i], pct_mt[i], pass[i])?;
    }
    f.flush()?;
    let n_pass = pass.iter().filter(|&&p| p).count();
    eprintln!("scQC-rna: {n_pass} of {n} cells pass (min_genes={:.1}, max_pct_mt={}), table: {}", log_min_genes.exp_m1(), a.max_pct_mt, a.output.display());
    if n_pass == 0 {
        eprintln!("scQC-rna: no cells pass QC");
        std::process::exit(2);
    }
    Ok(())
}
