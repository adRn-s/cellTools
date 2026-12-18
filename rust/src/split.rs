use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, Write};
use std::path::Path;
use std::process;

use anyhow::{anyhow, Context, Result};
use clap::Parser;
use csv::ReaderBuilder;
use nix::sys::resource::{getrlimit, setrlimit, Resource, RLIM_INFINITY};
use rust_htslib::bam::{self, Read, Header, Format};
use rust_htslib::bgzf::Writer as BgzfWriter;
use rust_htslib::htslib::tbx_conf_bed;
use rust_htslib::htslib::tbx_index_build;
use rust_htslib::tbx::{self, Read as TbxRead};
use rust_htslib::tpool::ThreadPool;
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};

const FD_RESERVE: u64 = 64;

fn _safe(name: &str) -> String {
    name.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' || c == '.' {
                c
            } else {
                '_'
            }
        })
        .collect()
}

fn read_clusters(path: &Path) -> Result<HashMap<String, String>> {
    let mut out = HashMap::new();
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut rdr = ReaderBuilder::new()
        .delimiter(b'\t')
        .has_headers(false)
        .flexible(true)
        .from_reader(BufReader::new(file));
    for result in rdr.records() {
        let record = result.with_context(|| format!("read {}", path.display()))?;
        if record.get(0).is_some_and(|b| b.starts_with('#')) || record.iter().all(|f| f.trim().is_empty()) {
            continue;
        }
        if record.len() != 2 {
            return Err(anyhow!(
                "{}: expected 2 columns, got {}: {:?}",
                path.display(),
                record.len(),
                record.iter().collect::<Vec<_>>()
            ));
        }
        let barcode = record.get(0).unwrap().to_string();
        let cluster = record.get(1).unwrap().to_string();
        if let Some(prev) = out.get(&barcode) {
            if *prev != cluster {
                return Err(anyhow!(
                    "{}: barcode {:?} assigned to two clusters ({:?} and {:?})",
                    path.display(),
                    barcode,
                    prev,
                    cluster
                ));
            }
        }
        out.insert(barcode, cluster);
    }
    let mut seen = HashMap::new();
    for cl in out.values().collect::<std::collections::HashSet<_>>() {
        let safe = _safe(cl);
        let other = seen.entry(safe.clone()).or_insert_with(|| cl.clone());
        if other != cl {
            return Err(anyhow!(
                "{}: clusters {:?} and {:?} both map to file name {:?}",
                path.display(),
                other,
                cl,
                safe
            ));
        }
    }
    Ok(out)
}

fn raise_nofile(n_clusters: u64) -> Result<u64> {
    let need = n_clusters + FD_RESERVE;
    let (soft, hard) = getrlimit(Resource::RLIMIT_NOFILE).context("getrlimit")?;
    if hard != RLIM_INFINITY && need > hard as u64 {
        eprintln!(
            "{} clusters need ~{} open files but the hard limit is {}; ask an admin to raise it (ulimit -Hn) or merge clusters",
            n_clusters, need, hard
        );
        process::exit(1);
    }
    if soft != RLIM_INFINITY && (soft as u64) < need {
        let new_soft = if hard != RLIM_INFINITY { hard as u64 } else { need };
        setrlimit(Resource::RLIMIT_NOFILE, new_soft, hard).context("setrlimit")?;
        Ok(new_soft)
    } else {
        Ok(soft as u64)
    }
}

fn split_bam(
    bam_path: &Path,
    clusters: &HashMap<String, String>,
    outdir: &Path,
    tag: &str,
    threads: u32,
) -> Result<HashMap<String, u64>> {
    std::fs::create_dir_all(outdir)?;
    let mut counts: HashMap<String, u64> = HashMap::new();
    let mut outs: HashMap<String, bam::Writer> = HashMap::new();

    let mut src = bam::Reader::from_path(bam_path).with_context(|| format!("open {}", bam_path.display()))?;
    let header_view = src.header();
    let header = Header::from_template(header_view);
    let pool = ThreadPool::new(threads)?;
    src.set_thread_pool(&pool)?;

    for read in src.records() {
        let read = read?;
        let cb = match read.aux(tag.as_bytes()) {
            Ok(bam::record::Aux::String(s)) => s.to_string(),
            _ => continue,
        };
        let cl = match clusters.get(&cb) {
            Some(c) => c,
            None => continue,
        };
        let writer = match outs.entry(cl.clone()) {
            std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
            std::collections::hash_map::Entry::Vacant(e) => {
                let out_path = outdir.join(format!("{}.bam", _safe(cl)));
                let mut w = bam::Writer::from_path(&out_path, &header, Format::Bam)
                    .with_context(|| format!("create {}", out_path.display()))?;
                w.set_thread_pool(&pool).context("attach thread pool")?;
                e.insert(w)
            }
        };
        writer.write(&read).with_context(|| format!("write to {}", cl))?;
        *counts.entry(cl.clone()).or_insert(0) += 1;
    }
    drop(src);

    // Explicitly drop all writers to ensure files are closed before indexing
    let clusters: Vec<String> = outs.keys().cloned().collect();
    drop(outs);

    for cl in clusters {
        let out_path = outdir.join(format!("{}.bam", _safe(&cl)));
        bam::index::build(&out_path, None, bam::index::Type::Bai, 0)
            .with_context(|| format!("index {}", out_path.display()))?;
    }
    Ok(counts)
}

fn split_fragments(
    frag_path: &Path,
    clusters: &HashMap<String, String>,
    outdir: &Path,
    threads: u32,
) -> Result<HashMap<String, u64>> {
    std::fs::create_dir_all(outdir)?;
    let mut counts: HashMap<String, u64> = HashMap::new();
    let mut outs: HashMap<String, BgzfWriter> = HashMap::new();

    let pool = ThreadPool::new(threads)?;
    let mut src = tbx::Reader::from_path(frag_path).with_context(|| format!("open {}", frag_path.display()))?;

    // Fetch all contigs (like pysam.TabixFile.fetch() with no args)
    for contig in src.seqnames() {
        let tid = src.tid(&contig).with_context(|| format!("contig {} not in tabix index", contig))?;
        src.fetch(tid, 0, i64::MAX as u64).with_context(|| format!("fetch {}", contig))?;

        for record in src.records() {
            let line = record?;
            let line_str = String::from_utf8_lossy(&line);
            let fields: Vec<&str> = line_str.split('\t').take(4).collect();
            if fields.len() < 4 {
                continue;
            }
            let cb = fields[3];
            let cl = match clusters.get(cb) {
                Some(c) => c,
                None => continue,
            };
            let writer = match outs.entry(cl.clone()) {
                std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                std::collections::hash_map::Entry::Vacant(e) => {
                    let out_path = outdir.join(format!("{}.fragments.tsv.gz", _safe(cl)));
                    let mut w = BgzfWriter::from_path(&out_path)
                        .with_context(|| format!("create {}", out_path.display()))?;
                    w.set_thread_pool(&pool).context("attach thread pool")?;
                    e.insert(w)
                }
            };
            writer.write_all(line_str.as_bytes())?;
            writer.write_all(b"\n")?;
            *counts.entry(cl.clone()).or_insert(0) += 1;
        }
    }
    drop(src);

    // Collect cluster names before dropping writers
    let clusters: Vec<String> = outs.keys().cloned().collect();
    // Drop all writers to ensure files are properly closed (bgzf_close)
    drop(outs);

    for cl in clusters {
        let out_path = outdir.join(format!("{}.fragments.tsv.gz", _safe(&cl)));
        let c_path = std::ffi::CString::new(out_path.to_string_lossy().as_ref()).unwrap();
        let ret = unsafe { tbx_index_build(c_path.as_ptr(), -1, &tbx_conf_bed) };
        if ret != 0 {
            return Err(anyhow!("tabix index build failed for {}", out_path.display()));
        }
    }

    Ok(counts)
}

#[derive(Parser, Debug)]
#[command(name = "cellSplit", version, about = "Split a CB-tagged BAM or 10x fragments.tsv.gz into one file per cluster.")]
struct Args {
    #[arg(short, long, required = true, help = "BAM (.bam) or tabix-indexed fragments (.tsv.gz)")]
    input: String,
    #[arg(short, long, required = true, help = "TSV: barcode<TAB>cluster")]
    clusters: String,
    #[arg(short, long, required = true, help = "Output directory")]
    outdir: String,
    #[arg(long, default_value = "CB", help = "BAM barcode tag (default CB)")]
    tag: String,
    #[arg(long, help = "fail if any output file already exists (default: overwrite)")]
    no_overwrite: bool,
    #[arg(short = 'p', long = "threads", default_value_t = 16, help = "htslib threads: one shared pool for the reader and all writers")]
    threads: u32,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() -> Result<()> {
    let args = Args::parse();
    let v = Verbosity::new("cellSplit", args.verbose.count);
    let clusters = read_clusters(Path::new(&args.clusters))?;
    raise_nofile(clusters.values().collect::<std::collections::HashSet<_>>().len() as u64)?;
    v.medium(format_args!("{} barcodes", clusters.len()));
    if v.enabled(Level::High) {
        v.high(format_args!("input {}: {} bytes", args.input, std::fs::metadata(&args.input)?.len()));
    }
    v.lap("read clusters");

    if args.no_overwrite {
        let suffix = if args.input.ends_with(".bam") {
            ".bam"
        } else {
            ".fragments.tsv.gz"
        };
        let mut clash = Vec::new();
        for cl in clusters.values().collect::<std::collections::HashSet<_>>() {
            let out_path = Path::new(&args.outdir).join(format!("{}{}", _safe(cl), suffix));
            if out_path.exists() {
                clash.push(out_path);
            }
        }
        if !clash.is_empty() {
            clash.sort();
            eprintln!(
                "--no-overwrite: {} output file(s) exist, e.g. {}",
                clash.len(),
                clash[0].display()
            );
            process::exit(1);
        }
    }

    let counts = if args.input.ends_with(".bam") {
        split_bam(Path::new(&args.input), &clusters, Path::new(&args.outdir), &args.tag, args.threads.max(1))?
    } else {
        split_fragments(Path::new(&args.input), &clusters, Path::new(&args.outdir), args.threads.max(1))?
    };
    v.lap("split");
    v.medium(format_args!("{} clusters, {} records written", counts.len(), counts.values().sum::<u64>()));

    let mut sorted: Vec<_> = counts.into_iter().collect();
    sorted.sort_by(|a, b| a.0.cmp(&b.0));
    let is_empty = sorted.is_empty();
    for (cl, n) in sorted {
        eprintln!("{}\t{}", cl, n);
    }
    if is_empty {
        eprintln!("no records matched any barcode in --clusters");
        process::exit(1);
    }
    Ok(())
}

#[cfg(test)]
mod test_util;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_util::{tmpdir, write_fragments, write_text};

    fn clusters_file(tag: &str, body: &str) -> std::path::PathBuf {
        let p = tmpdir(tag).join("clusters.tsv");
        write_text(&p, body);
        p
    }

    #[test]
    fn safe_replaces_everything_but_alnum_dash_underscore_dot() {
        assert_eq!(_safe("C1"), "C1");
        assert_eq!(_safe("a b/c:d"), "a_b_c_d");
        assert_eq!(_safe("T-cell_1.5"), "T-cell_1.5");
    }

    #[test]
    fn read_clusters_skips_comments_and_blank_lines() {
        let p = clusters_file("split_ok", "# header\nAAA\tC1\n\nBBB\tC2\nAAA\tC1\n");
        let m = read_clusters(&p).unwrap();
        assert_eq!(m.len(), 2);
        assert_eq!(m["AAA"], "C1");
        assert_eq!(m["BBB"], "C2");
    }

    #[test]
    fn read_clusters_rejects_wrong_column_count() {
        let p = clusters_file("split_cols", "AAA\tC1\textra\n");
        let e = read_clusters(&p).unwrap_err();
        assert!(format!("{e:#}").contains("expected 2 columns, got 3"), "{e:#}");
    }

    #[test]
    fn read_clusters_rejects_barcode_in_two_clusters() {
        let p = clusters_file("split_dup", "AAA\tC1\nAAA\tC2\n");
        let e = read_clusters(&p).unwrap_err();
        assert!(format!("{e:#}").contains("assigned to two clusters"), "{e:#}");
    }

    #[test]
    fn read_clusters_rejects_names_that_collide_after_sanitising() {
        let p = clusters_file("split_collide", "AAA\ta b\nBBB\ta_b\n");
        let e = read_clusters(&p).unwrap_err();
        assert!(format!("{e:#}").contains("both map to file name"), "{e:#}");
    }

    #[test]
    fn split_fragments_writes_one_indexed_file_per_cluster_and_counts_lines() {
        let d = tmpdir("split_frags");
        let f = d.join("frags.tsv.gz");
        write_fragments(
            &f,
            &[
                "chr1\t10\t60\tAAA\t1",
                "chr1\t20\t70\tZZZ\t1", // not in any cluster: dropped
                "chr1\t30\t80\tBBB\t1",
                "chr2\t5\t55\tAAA\t1",
            ],
        );
        let cl: HashMap<String, String> =
            [("AAA".to_string(), "C 1".to_string()), ("BBB".to_string(), "C2".to_string())].into();
        let out = d.join("out");
        let counts = split_fragments(&f, &cl, &out, 1).unwrap();
        assert_eq!(counts["C 1"], 2);
        assert_eq!(counts["C2"], 1);
        assert_eq!(counts.len(), 2);
        let c1 = out.join("C_1.fragments.tsv.gz");
        assert!(out.join("C_1.fragments.tsv.gz.tbi").exists());
        assert!(out.join("C2.fragments.tsv.gz.tbi").exists());
        // the written file is a valid tabix file holding exactly that cluster's lines
        let mut r = tbx::Reader::from_path(&c1).unwrap();
        let mut n = 0;
        for contig in r.seqnames() {
            let tid = r.tid(&contig).unwrap();
            r.fetch(tid, 0, i64::MAX as u64).unwrap();
            for rec in r.records() {
                assert!(String::from_utf8(rec.unwrap()).unwrap().contains("\tAAA\t"));
                n += 1;
            }
        }
        assert_eq!(n, 2);
    }
}