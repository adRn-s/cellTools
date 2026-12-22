//! cellQC-rna-rs: per-cell RNA QC from a count matrix (10x h5, Cell Ranger v2 h5, h5ad, loom, MTX, dense csv/tsv), written as an AnnData zarr with the raw counts, the metrics and
//! the `pass_qc` gate of every cell (see `rna_core::write_qc_store`).
//!
//! Filters nothing: cellRNA-rs reads this store on its own, so the thresholds are settled here and counts and
//! gate travel together. `--table` also writes the metrics as a TSV (`cellRNA -i <h5> --qc <table>` reads it).
//! Next to the store goes `<stem>.cellQC-rna.decisions.json` (what `auto` resolved to, cells failing each gate).

use anyhow::{Context, Result};
use celltools_graph::decisions::Decisions;
use celltools_graph::metrics::{gate_log_count_threshold, gate_log_threshold, gate_log_upper_threshold, median};
use celltools_graph::rna_core::{read_gex, write_qc_store, RnaQc};
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use clap::Parser;
use std::io::Write;
use std::path::PathBuf;

const RULE_LOWER: &str = "MAD lower bound (3 x 1.4826 x MAD) on log1p ";
const RULE_UPPER: &str = "MAD upper bound (3 x 1.4826 x MAD) on log1p ";

#[derive(Parser, Debug)]
#[command(name = "cellQC-rna", about = "Per-cell RNA QC (total counts, genes, % mito) and pass/fail gate from a count matrix")]
struct Args {
    #[arg(short, long, help = "count matrix: 10x .h5, Cell Ranger v2 .h5, .h5ad, .loom, MTX directory or matrix.mtx[.gz], dense .csv/.tsv/.txt[.gz]")]
    input: PathBuf,
    #[arg(short, long, help = "output AnnData zarr: raw counts, QC metrics and pass_qc of every cell; the input of cellRNA")]
    output: PathBuf,
    #[arg(long, help = "also write the metrics and pass_qc as a TSV, for cellRNA -i <h5> --qc <this file>")]
    table: Option<PathBuf>,
    /// Cell gate: n_genes >= this. "auto" derives it from the data
    /// (MAD lower bound on log1p n_genes, k=3).
    #[arg(long, default_value = "200")]
    min_genes: String,
    /// Cell gate: n_genes <= this (off unless given). "auto": MAD upper bound on log1p n_genes, k=3.
    #[arg(long)]
    max_genes: Option<String>,
    /// Cell gate: total_counts >= this (off unless given). "auto": MAD lower bound on log1p total_counts, k=3.
    /// "droplet": barcode-rank knee (steepest drop of the log-log rank curve), for input that holds the empty droplets too (raw matrix).
    #[arg(long)]
    min_counts: Option<String>,
    /// Cell gate: total_counts <= this (off unless given). "auto": MAD upper bound on log1p total_counts, k=3.
    #[arg(long)]
    max_counts: Option<String>,
    /// Cell gate: log10(n_genes) / log10(total_counts) >= this (off unless given; numeric only).
    #[arg(long)]
    min_complexity: Option<f64>,
    /// Cell gate: pct_mt >= this (off unless given; numeric only).
    #[arg(long)]
    min_pct_mt: Option<f64>,
    /// Cell gate: pct_mt < this. Numeric only (no `auto`: pct_mt is near zero in nuclei).
    #[arg(long, default_value_t = 20.0)]
    max_pct_mt: f64,
    #[arg(long, default_value = "MT-")]
    mt_prefix: String,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellQC-rna: {e:#}");
        std::process::exit(1);
    }
}

/// A gate threshold as the gate applies it: in log1p space (`log`, for the metrics that are gated on a log1p
/// scale) and as the plain number (`value`), and whether it came from `auto`.
struct Thr {
    log: f64,
    value: f64,
    /// resolved from the data (`auto` or `droplet`), not given as a number
    auto: bool,
    droplet: bool,
}

fn resolve(arg: &str, upper: bool, flag: &str, log_values: &[f64], metric: &str) -> Result<Thr> {
    let log = if upper {
        gate_log_upper_threshold(arg, flag, log_values, "cellQC-rna", metric, 1)?
    } else {
        gate_log_count_threshold(arg, flag, log_values, "cellQC-rna", metric, 1)?
    };
    let droplet = arg == "droplet";
    let auto = droplet || arg == "auto";
    // exp_m1 of a knee cutoff is the cutoff to float rounding; round it back to the count
    let value = if droplet { log.exp_m1().round() } else if auto { log.exp_m1().max(0.0) } else { arg.parse::<f64>()?.max(0.0) };
    Ok(Thr { log, value, auto, droplet })
}

/// The thresholds of every gate; `None` = off. The log1p ones compare against log1p metric values.
struct Gates {
    min_genes: f64,
    max_genes: Option<f64>,
    min_counts: Option<f64>,
    max_counts: Option<f64>,
    min_complexity: Option<f64>,
    min_pct_mt: Option<f64>,
    max_pct_mt: f64,
}

/// Per-cell metrics the gates read (`log_*` are log1p).
struct Metrics<'a> {
    log_genes: &'a [f64],
    log_total: &'a [f64],
    complexity: &'a [f64],
    pct_mt: &'a [f64],
}

/// `pass_qc` of every cell and, per active gate (name = workflow field), how many cells fail it (a cell can fail
/// several).
fn apply(g: &Gates, m: &Metrics) -> (Vec<bool>, Vec<(&'static str, usize)>) {
    type Test<'a> = Box<dyn Fn(usize) -> bool + 'a>;
    let mut tests: Vec<(&'static str, Test)> = vec![("min_genes", Box::new(|c| m.log_genes[c] >= g.min_genes))];
    if let Some(t) = g.max_genes {
        tests.push(("max_genes", Box::new(move |c| m.log_genes[c] <= t)));
    }
    if let Some(t) = g.min_counts {
        tests.push(("min_counts", Box::new(move |c| m.log_total[c] >= t)));
    }
    if let Some(t) = g.max_counts {
        tests.push(("max_counts", Box::new(move |c| m.log_total[c] <= t)));
    }
    if let Some(t) = g.min_complexity {
        tests.push(("min_complexity", Box::new(move |c| m.complexity[c] >= t)));
    }
    if let Some(t) = g.min_pct_mt {
        tests.push(("min_pct_mt", Box::new(move |c| m.pct_mt[c] >= t)));
    }
    tests.push(("max_pct_mt", Box::new(|c| m.pct_mt[c] < g.max_pct_mt)));
    let n = m.pct_mt.len();
    let pass = (0..n).map(|c| tests.iter().all(|(_, t)| t(c))).collect();
    let failed = tests.iter().map(|(name, t)| (*name, (0..n).filter(|&c| !t(c)).count())).collect();
    (pass, failed)
}

/// log10(n_genes) / log10(total_counts); 0 when total_counts <= 1 (log10 of 1 is 0, of 0 is -inf).
fn complexity(n_genes: usize, total: f64) -> f64 {
    if total <= 1.0 || n_genes == 0 {
        0.0
    } else {
        (n_genes as f64).log10() / total.log10()
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellQC-rna", a.verbose.count);
    let m = read_gex(&a.input)?;
    v.high(format_args!("input: {} cells x {} genes, {} nonzero", m.counts.nrows(), m.gene_names.len(), m.counts.nnz()));
    v.lap("read h5");
    let mut dec = Decisions::new("cellQC-rna", "qc");
    let is_mt: Vec<bool> = m.gene_names.iter().map(|g| g.starts_with(&a.mt_prefix)).collect();
    let mt_genes = is_mt.iter().filter(|&&x| x).count();
    if mt_genes == 0 {
        eprintln!("cellQC-rna: warning: --mt-prefix '{}' matches no genes (match is case-sensitive; mouse uses 'mt-')", a.mt_prefix);
        dec.warn(format!("no gene matches --mt-prefix '{}' (the match is case-sensitive; mouse uses 'mt-'), so pct_mt is 0 for every cell", a.mt_prefix));
    }
    v.medium(format_args!("--mt-prefix '{}' matches {mt_genes} genes", a.mt_prefix));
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
    let cplx: Vec<f64> = (0..n).map(|c| complexity(n_genes[c], total[c])).collect();
    v.lap("per-cell metrics");

    let log_ng: Vec<f64> = n_genes.iter().map(|&g| (g as f64).ln_1p()).collect();
    let log_total: Vec<f64> = total.iter().map(|&t| t.ln_1p()).collect();
    // Gates on log1p values: "auto" is the MAD bound (no round-trip, no clamp needed).
    let log_min_genes = gate_log_threshold(&a.min_genes, "--min-genes", &log_ng, "cellQC-rna", "n_genes", 1)?;
    let min_genes = log_min_genes.exp_m1();
    let min_genes_value = if a.min_genes == "auto" { min_genes.max(0.0) } else { a.min_genes.parse::<f64>()?.max(0.0) };
    let max_genes = a.max_genes.as_deref().map(|s| resolve(s, true, "--max-genes", &log_ng, "n_genes")).transpose()?;
    let min_counts = a.min_counts.as_deref().map(|s| resolve(s, false, "--min-counts", &log_total, "total_counts")).transpose()?;
    let max_counts = a.max_counts.as_deref().map(|s| resolve(s, true, "--max-counts", &log_total, "total_counts")).transpose()?;

    let gates = Gates {
        min_genes: log_min_genes,
        max_genes: max_genes.as_ref().map(|t| t.log),
        min_counts: min_counts.as_ref().map(|t| t.log),
        max_counts: max_counts.as_ref().map(|t| t.log),
        min_complexity: a.min_complexity,
        min_pct_mt: a.min_pct_mt,
        max_pct_mt: a.max_pct_mt,
    };
    let (pass, failed_by) = apply(&gates, &Metrics { log_genes: &log_ng, log_total: &log_total, complexity: &cplx, pct_mt: &pct_mt });

    // The auto ones, by workflow field name.
    if a.min_genes == "auto" {
        dec.resolve("min_genes", min_genes_value, &format!("{RULE_LOWER}n_genes"));
    }
    for (name, thr, rule) in [
        ("max_genes", &max_genes, format!("{RULE_UPPER}n_genes")),
        ("min_counts", &min_counts, format!("{RULE_LOWER}total_counts")),
        ("max_counts", &max_counts, format!("{RULE_UPPER}total_counts")),
    ] {
        if let Some(t) = thr.as_ref().filter(|t| t.auto) {
            let rule = if t.droplet { "barcode-rank knee on total_counts".to_string() } else { rule };
            dec.resolve(name, t.value, &rule);
        }
    }

    let mut extra: Vec<(&'static str, f64)> = vec![];
    for (name, v) in [
        ("max_genes", max_genes.as_ref().map(|t| t.value)),
        ("min_counts", min_counts.as_ref().map(|t| t.value)),
        ("max_counts", max_counts.as_ref().map(|t| t.value)),
        ("min_complexity", a.min_complexity),
        ("min_pct_mt", a.min_pct_mt),
    ] {
        if let Some(v) = v {
            extra.push((name, v));
        }
    }
    let thresholds = serde_json::json!({
        "min_genes": min_genes_value,
        "max_genes": max_genes.as_ref().map(|t| t.value),
        "min_counts": min_counts.as_ref().map(|t| t.value),
        "max_counts": max_counts.as_ref().map(|t| t.value),
        "min_complexity": a.min_complexity,
        "min_pct_mt": a.min_pct_mt,
        "max_pct_mt": a.max_pct_mt,
    });
    v.medium(format_args!("thresholds {thresholds}"));
    for (name, k) in &failed_by {
        v.medium(format_args!("gate {name}: {k} of {n} cells fail"));
    }
    if v.enabled(Level::High) {
        let ng: Vec<f64> = n_genes.iter().map(|&g| g as f64).collect();
        v.high(format_args!("median n_genes {:.0}, median pct_mt {:.2}", median(&ng), median(&pct_mt)));
    }
    v.lap("gates");

    let qc = RnaQc { total: &total, n_genes: &n_genes, pct_mt: &pct_mt, complexity: &cplx, pass: &pass, min_genes, max_pct_mt: a.max_pct_mt, mt_prefix: &a.mt_prefix, extra };
    write_qc_store(&a.output, &m, &qc)?;
    v.lap("write store");
    if let Some(t) = &a.table {
        let mut f = std::io::BufWriter::new(std::fs::File::create(t).with_context(|| t.display().to_string())?);
        writeln!(f, "barcode\ttotal_counts\tn_genes_by_counts\tpct_counts_mt\tcomplexity\tpass_qc")?;
        for i in 0..n {
            writeln!(f, "{}\t{}\t{}\t{}\t{}\t{}", m.barcodes[i], total[i], n_genes[i], pct_mt[i], cplx[i], pass[i])?;
        }
        f.flush()?;
        v.lap("write TSV");
    }
    let n_pass = pass.iter().filter(|&&p| p).count();

    dec.count("cells_in", n);
    dec.count("cells_pass", n_pass);
    let mut fb = serde_json::Map::new();
    for (name, k) in &failed_by {
        fb.insert((*name).to_string(), (*k).into());
    }
    dec.count("failed_by", serde_json::Value::Object(fb));
    dec.diagnostic("thresholds", thresholds);
    dec.diagnostic("mt_genes", mt_genes);
    dec.write(&a.output)?;

    eprintln!("cellQC-rna: {n_pass} of {n} cells pass (min_genes={:.1}, max_pct_mt={}), store: {}", min_genes, a.max_pct_mt, a.output.display());
    if n_pass == 0 {
        eprintln!("cellQC-rna: no cells pass QC");
        std::process::exit(2);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gates() -> Gates {
        Gates { min_genes: 0.0, max_genes: None, min_counts: None, max_counts: None, min_complexity: None, min_pct_mt: None, max_pct_mt: 20.0 }
    }

    #[test]
    fn every_gate_has_its_own_direction_and_failures_are_counted_per_gate() {
        // cell:      0     1     2     3
        let genes = [100usize, 300, 1000, 5000];
        let total = [200.0, 900.0, 4000.0, 90000.0];
        let pct = [0.0, 5.0, 25.0, 0.01];
        let lg: Vec<f64> = genes.iter().map(|&g| (g as f64).ln_1p()).collect();
        let lt: Vec<f64> = total.iter().map(|&t| f64::ln_1p(t)).collect();
        let cx: Vec<f64> = (0..4).map(|c| complexity(genes[c], total[c])).collect();
        let m = Metrics { log_genes: &lg, log_total: &lt, complexity: &cx, pct_mt: &pct };
        let fb = |g: &Gates| apply(g, &m);

        // defaults: only max_pct_mt (strictly below 20) bites: cell 2
        let (pass, f) = fb(&gates());
        assert_eq!(pass, vec![true, true, false, true]);
        assert_eq!(f, vec![("min_genes", 0), ("max_pct_mt", 1)]);

        let (pass, f) = fb(&Gates { max_genes: Some(1000f64.ln_1p()), ..gates() }); // n_genes <= 1000, equality passes
        assert_eq!(pass, vec![true, true, false, false]);
        assert_eq!(f[1], ("max_genes", 1));

        let (pass, _) = fb(&Gates { min_counts: Some(900f64.ln_1p()), ..gates() }); // total >= 900, equality passes
        assert_eq!(pass, vec![false, true, false, true]);

        let (pass, _) = fb(&Gates { max_counts: Some(900f64.ln_1p()), max_pct_mt: 100.0, ..gates() });
        assert_eq!(pass, vec![true, true, false, false]);

        let (pass, f) = fb(&Gates { min_pct_mt: Some(5.0), ..gates() }); // pct >= 5, equality passes
        assert_eq!(pass, vec![false, true, false, false]);
        assert_eq!(f[1], ("min_pct_mt", 2));

        // complexity: cell 0 = log10(100)/log10(200) = 0.869, cell 3 = 0.7478
        let (pass, f) = fb(&Gates { min_complexity: Some(0.8), ..gates() });
        assert_eq!(pass, vec![true, true, false, false]);
        assert_eq!(f[1], ("min_complexity", 1));

        // a cell failing several gates counts for each
        let (_, f) = fb(&Gates { max_genes: Some(10f64.ln_1p()), min_pct_mt: Some(1.0), ..gates() });
        assert_eq!(f.iter().find(|(n, _)| *n == "max_genes").unwrap().1, 4);
        assert_eq!(f.iter().find(|(n, _)| *n == "min_pct_mt").unwrap().1, 2); // cells 0 and 3
    }

    #[test]
    fn auto_upper_bound_cuts_the_high_tail_only() {
        // 1..=19 genes: median 10, MAD 5 in plain values; on log1p the same ordering holds.
        let lg: Vec<f64> = (1..=19).map(|g| f64::ln_1p(g as f64 * 100.0)).collect();
        let t = gate_log_upper_threshold("auto", "--max-genes", &lg, "cellQC-rna", "n_genes", 1).unwrap();
        assert!(t > celltools_graph::metrics::median(&lg));
        let n = lg.len();
        let pct = vec![0.0; n];
        let cx = vec![1.0; n];
        let m = Metrics { log_genes: &lg, log_total: &lg, complexity: &cx, pct_mt: &pct };
        let (pass, _) = apply(&Gates { max_genes: Some(t), ..gates() }, &m);
        assert_eq!(pass.iter().filter(|&&p| !p).count(), lg.iter().filter(|&&v| v > t).count());
        assert!(pass[0] && pass[n / 2]); // the low and middle cells stay
        // a number is read as plain value: log1p of it
        let t = gate_log_upper_threshold("1500", "--max-genes", &lg, "cellQC-rna", "n_genes", 1).unwrap();
        assert!((t - 1500f64.ln_1p()).abs() < 1e-12);
        assert!(gate_log_upper_threshold("x", "--max-genes", &lg, "cellQC-rna", "n_genes", 1).is_err());
    }

    #[test]
    fn complexity_is_zero_when_it_is_undefined() {
        assert_eq!(complexity(0, 0.0), 0.0);
        assert_eq!(complexity(1, 1.0), 0.0);
        assert_eq!(complexity(5, 1.0), 0.0);
        assert!((complexity(100, 10000.0) - 0.5).abs() < 1e-12);
    }
}
