use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};
use bigtools::beddata::BedParserStreamingIterator;
use bigtools::{BigWigWrite, Value};
use clap::Parser;
use flate2::read::MultiGzDecoder;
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

/// Scale applied to raw fragment counts per bin (same f32 arithmetic as deepTools bamCoverage).
/// CPM: counts per million fragments. RPKM: per million fragments and per kb of bin.
fn scale_factor(method: &str, mapped: u32, bin: u32) -> f32 {
    let per_million = mapped as f32 / 1e6;
    match method {
        "RPKM" => 1.0 / (per_million * (bin as f32 / 1000.0)),
        _ => 1.0 / per_million,
    }
}

/// Write the merged runs as bedGraph (plain text) or bigWig (bigtools, chromosomes in `lines` order).
fn write_track(
    lines: Vec<(String, Value)>,
    output: &str,
    format: &str,
    chromsizes: HashMap<String, u32>,
) -> Result<()> {
    if format == "bedgraph" {
        let mut w = BufWriter::new(File::create(output).with_context(|| format!("create {output}"))?);
        for (chrom, v) in &lines {
            writeln!(w, "{chrom}\t{}\t{}\t{}", v.start, v.end, v.value)?;
        }
        w.flush().with_context(|| format!("write {output}"))?;
    } else {
        let vals = BedParserStreamingIterator::wrap_infallible_iter(lines.into_iter(), false);
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(1)
            .build()
            .context("tokio runtime for bigWig writing")?;
        BigWigWrite::create_file(output, chromsizes)
            .with_context(|| format!("create bigWig {output}"))?
            .write(vals, runtime)
            .map_err(|e| anyhow!("write bigWig {output}: {e}"))?;
    }
    Ok(())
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
        "CPM" | "RPKM" => scale_factor(&args.normalize, mapped, args.bin_size),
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
    write_track(lines, &args.output, &format, chromsizes)?;
    v.lap("write covfile");
    eprintln!("{mapped} fragments, scale {scale}, wrote {}", args.output);
    Ok(())
}

#[cfg(test)]
mod test_util;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_util::{tmpdir, write_gz, write_text};

    fn sizes() -> Vec<(String, u32)> {
        vec![("chr1".to_string(), 1000), ("chr2".to_string(), 95)]
    }

    #[test]
    fn read_chrom_sizes_keeps_file_order_and_skips_comments() {
        let d = tmpdir("fc_sizes");
        let p = d.join("s.tsv");
        write_text(&p, "#c\n\nchr2\t95\nchr1\t1000\n");
        assert_eq!(
            read_chrom_sizes(p.to_str().unwrap()).unwrap(),
            vec![("chr2".to_string(), 95), ("chr1".to_string(), 1000)]
        );
    }

    #[test]
    fn read_chrom_sizes_rejects_one_column_and_bad_length() {
        let d = tmpdir("fc_sizes_bad");
        let p = d.join("one.tsv");
        write_text(&p, "chr1\n");
        assert!(format!("{:#}", read_chrom_sizes(p.to_str().unwrap()).unwrap_err()).contains("expected 2 tab-separated columns"));
        let p = d.join("bad.tsv");
        write_text(&p, "chr1\tabc\n");
        assert!(format!("{:#}", read_chrom_sizes(p.to_str().unwrap()).unwrap_err()).contains("bad length"));
    }

    #[test]
    fn accumulate_adds_one_per_overlapped_bin_with_half_open_ends() {
        let d = tmpdir("fc_acc");
        let f = d.join("frags.tsv.gz");
        write_gz(
            &f,
            "# h\n\
             chr1\t0\t100\tAAA\t1\n\
             chr1\t50\t250\tAAA\t1\n\
             chr1\t300\t300\tAAA\t1\n\
             chr1\t400\t390\tAAA\t1\n\
             chrX\t0\t100\tAAA\t1\n\
             chr2\t90\t200\tAAA\t1\n\
             chr2\t500\t600\tAAA\t1\n",
        );
        let (bins, mapped) = accumulate(f.to_str().unwrap(), &sizes(), 100).unwrap();
        // [0,100) fills bin 0 only (end is exclusive); [50,250) fills bins 0,1,2
        let c1 = &bins["chr1"];
        assert_eq!(c1.len(), 10);
        assert_eq!(&c1[..4], &[2.0, 1.0, 1.0, 0.0]);
        // chr2 has 1 bin (length 95): the fragment is clipped to it, the one past the end is dropped
        assert_eq!(bins["chr2"], vec![1.0]);
        // empty (e <= s) fragments and fragments on unknown contigs are not counted
        assert_eq!(mapped, 3);
    }

    #[test]
    fn scale_factor_cpm_and_rpkm() {
        // 2e6 fragments: CPM 0.5; RPKM with 50 bp bins is 0.5 / 0.05 = 10
        assert_eq!(scale_factor("CPM", 2_000_000, 50), 0.5);
        assert!((scale_factor("RPKM", 2_000_000, 50) - 10.0).abs() < 1e-5);
    }

    #[test]
    fn write_track_bedgraph_lines() {
        let d = tmpdir("fc_write");
        let p = d.join("o.bg");
        let lines = vec![("chr1".to_string(), Value { start: 0, end: 50, value: 2.0 })];
        write_track(lines, p.to_str().unwrap(), "bedgraph", HashMap::new()).unwrap();
        assert_eq!(std::fs::read_to_string(&p).unwrap(), "chr1\t0\t50\t2\n");
    }

    #[test]
    fn accumulate_rejects_short_lines_and_bad_coordinates() {
        let d = tmpdir("fc_acc_bad");
        let f = d.join("short.tsv.gz");
        write_gz(&f, "chr1\t10\n");
        let e = accumulate(f.to_str().unwrap(), &sizes(), 100).unwrap_err();
        assert!(format!("{e:#}").contains(":1: expected >=3 tab-separated columns"), "{e:#}");
        let f = d.join("bad.tsv.gz");
        write_gz(&f, "chr1\t10\t20\tAAA\t1\nchr1\tx\t20\tAAA\t1\n");
        let e = accumulate(f.to_str().unwrap(), &sizes(), 100).unwrap_err();
        assert!(format!("{e:#}").contains(":2: bad start"), "{e:#}");
    }
}
