use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};
use bigtools::Value;
use clap::Parser;
use flate2::read::MultiGzDecoder;
use hp::filehandler::write_covfile;
use hp::normalization::{scale_factor, Normalization};
use rust_htslib::bam::{self, Read};
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};

#[derive(Parser, Debug)]
#[command(
    name = "cellFragCoverage-atac",
    version,
    about = "Binned coverage track (bigWig/bedGraph) from a 10x fragments.tsv.gz"
)]
struct Args {
    #[arg(short, long, help = "fragments.tsv.gz (chrom, start, end, barcode, count)")]
    input: String,
    #[arg(short, long, help = "output file")]
    output: String,
    #[arg(long, help = "2-column chrom<TAB>size file, or a BAM whose header supplies sizes")]
    chrom_sizes: String,
    #[arg(long, default_value_t = 50)]
    bin_size: u32,
    #[arg(long, default_value = "CPM", help = "CPM | RPKM | None")]
    normalize: String,
    #[arg(long, default_value = "bigwig", help = "bigwig | bedgraph")]
    format: String,
    #[arg(long, help = "restrict to one chromosome")]
    region: Option<String>,
    #[command(flatten)]
    verbose: VerbosityArg,
}

/// Chromosome (name, length) pairs in file/header order.
fn read_chrom_sizes(path: &str) -> Result<Vec<(String, u32)>> {
    if path.ends_with(".bam") {
        let r = bam::Reader::from_path(path).with_context(|| format!("open {path}"))?;
        let h = r.header();
        Ok((0..h.target_count())
            .map(|tid| {
                (
                    String::from_utf8_lossy(h.tid2name(tid)).into_owned(),
                    h.target_len(tid).unwrap_or(0) as u32,
                )
            })
            .collect())
    } else {
        let f = File::open(path).with_context(|| format!("open {path}"))?;
        let mut out = Vec::new();
        for line in BufReader::new(f).lines() {
            let line = line?;
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut it = line.split('\t');
            let (Some(c), Some(l)) = (it.next(), it.next()) else {
                bail!("{path}: expected 2 tab-separated columns: {line:?}");
            };
            out.push((c.to_string(), l.parse().with_context(|| format!("{path}: bad length {l:?}"))?));
        }
        Ok(out)
    }
}

/// Accumulate per-bin fragment counts. A fragment [s,e) adds 1 to every bin it overlaps.
/// Returns (bins per chromosome, number of fragments counted).
fn accumulate(
    input: &str,
    sizes: &[(String, u32)],
    bin: u32,
) -> Result<(HashMap<String, Vec<f32>>, u32)> {
    let mut bins: HashMap<String, Vec<f32>> = sizes
        .iter()
        .map(|(c, l)| (c.clone(), vec![0f32; l.div_ceil(bin) as usize]))
        .collect();
    let f = File::open(input).with_context(|| format!("open {input}"))?;
    let rdr = BufReader::new(MultiGzDecoder::new(f));
    let mut mapped: u32 = 0;
    let mut warned: std::collections::HashSet<String> = Default::default();
    for (n, line) in rdr.lines().enumerate() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let (Some(chrom), Some(s), Some(e)) = (it.next(), it.next(), it.next()) else {
            bail!("{input}:{}: expected >=3 tab-separated columns", n + 1);
        };
        let s: u32 = s.parse().with_context(|| format!("{input}:{}: bad start", n + 1))?;
        let e: u32 = e.parse().with_context(|| format!("{input}:{}: bad end", n + 1))?;
        let Some(v) = bins.get_mut(chrom) else {
            if warned.insert(chrom.to_string()) {
                eprintln!("warning: {chrom} not in chrom sizes; skipping its fragments");
            }
            continue;
        };
        if e <= s {
            continue;
        }
        let first = (s / bin) as usize;
        let last = (((e - 1) / bin) as usize).min(v.len().saturating_sub(1));
        if first >= v.len() {
            continue;
        }
        for x in &mut v[first..=last] {
            *x += 1.0;
        }
        mapped += 1;
    }
    Ok((bins, mapped))
}

fn main() -> Result<()> {
    let args = Args::parse();
    let v = Verbosity::new("cellFragCoverage-atac", args.verbose.count);
    if args.bin_size == 0 {
        bail!("--bin-size must be > 0");
    }
    if !Path::new(&args.input).exists() {
        bail!("input not found: {}", args.input);
    }
    if v.enabled(Level::High) {
        v.high(format_args!("input {}: {} bytes", args.input, std::fs::metadata(&args.input)?.len()));
    }
    let format = args.format.to_ascii_lowercase();
    if format != "bigwig" && format != "bedgraph" {
        bail!("--format must be bigwig or bedgraph, got {:?}", args.format);
    }
    let probe = File::create(&args.output).with_context(|| format!("create output {}", args.output))?;
    drop(probe);
    let mut sizes = read_chrom_sizes(&args.chrom_sizes)?;
    if let Some(r) = &args.region {
        sizes.retain(|(c, _)| c == r);
        if sizes.is_empty() {
            return Err(anyhow!("--region {r} not found in chrom sizes"));
        }
    }
    let (bins, mapped) = accumulate(&args.input, &sizes, args.bin_size)?;
    v.lap("read fragments");
    if mapped == 0 {
        bail!("no fragments counted (check chromosome naming vs --chrom-sizes)");
    }
    let scale = match args.normalize.as_str() {
        "None" => 1.0,
        m @ ("CPM" | "RPKM") => scale_factor(m.parse::<Normalization>()?, mapped, args.bin_size, 0, 0.0, None)?,
        other => bail!("unsupported --normalize {other} (use CPM, RPKM or None)"),
    };
    v.medium(format_args!("{mapped} fragments on {} chromosomes, normalize {} gives scale {scale}", sizes.len(), args.normalize));

    // bigWig needs lexicographic chromosome order (same as bamCoverage output).
    sizes.sort_by(|a, b| a.0.cmp(&b.0));
    // Merge adjacent equal non-zero bins.
    let mut lines: Vec<(String, Value)> = Vec::new();
    for (chrom, len) in &sizes {
        let v = &bins[chrom];
        let mut i = 0usize;
        while i < v.len() {
            if v[i] == 0.0 {
                i += 1;
                continue;
            }
            let mut j = i + 1;
            while j < v.len() && v[j] == v[i] {
                j += 1;
            }
            lines.push((
                chrom.clone(),
                Value {
                    start: i as u32 * args.bin_size,
                    end: (j as u32 * args.bin_size).min(*len),
                    value: v[i] * scale,
                },
            ));
            i = j;
        }
    }
    v.medium(format_args!("{} non-zero runs to write", lines.len()));
    v.lap("bin and merge");
    let chromsizes: HashMap<String, u32> = sizes.iter().cloned().collect();
    write_covfile(lines.into_iter(), &args.output, &format, chromsizes);
    v.lap("write covfile");
    eprintln!("{mapped} fragments, scale {scale}, wrote {}", args.output);
    Ok(())
}
