use anndata::{AnnData, AnnDataOp, ArrayData, ElemCollectionOp};
use anndata::data::{DataFrameIndex, DynCsrMatrix};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::{Parser, ValueEnum};
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{DataFrame, NamedFrom, Series};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Read};
use std::path::PathBuf;

/// Columns a fragments line must have: chrom, start, end, barcode, count.
const MIN_FRAG_COLS: usize = 5;

#[derive(Parser)]
#[command(
    name = "cellGeneMatrix-atac",
    version,
    about = "Count Tn5 insertions per cell and gene into AnnData (Zarr)"
)]
struct Args {
    #[arg(short = 'i', long = "input", required = true)]
    input: PathBuf,
    #[arg(short = 'o', long = "output", required = true)]
    output: PathBuf,
    #[arg(long = "chrom-sizes", required = true)]
    chrom_sizes: PathBuf,
    #[arg(long = "genes", required = true)]
    genes: PathBuf,
    #[arg(long = "upstream", default_value = "2000")]
    upstream: u64,
    #[arg(long = "downstream", default_value = "0")]
    downstream: u64,
    #[arg(long = "exclude-gene-body")]
    exclude_gene_body: bool,
    #[arg(long = "id-type", value_enum, ignore_case = true, default_value = "gene")]
    id_type: IdType,
    #[arg(short = 'p', long = "threads", default_value = "16")]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
}

#[derive(ValueEnum, Clone, Debug, PartialEq, Eq)]
enum IdType { Gene, Transcript }

fn gtf_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    for attr in attrs.split(';') {
        let attr = attr.trim();
        if attr.is_empty() { continue; }
        if let Some(pos) = attr.find(key) {
            let before = &attr[..pos].trim();
            if before.is_empty() || before.ends_with(' ') || before.ends_with('\t') {
                let after = &attr[pos + key.len()..].trim();
                if after.starts_with('"') {
                    if let Some(end_q) = after[1..].find('"') { return Some(&after[1..1 + end_q]); }
                }
            }
        }
    }
    None
}

#[derive(Debug)]
struct GtfRec { chrom: String, start: i64, end: i64, strand: char, id: String, gene_id: String, gene_name: String }

fn read_gtf(path: &PathBuf) -> Result<Vec<GtfRec>> {
    let mut text = String::new();
    let file = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    if path.extension().is_some_and(|e| e == "gz") {
        flate2::read::MultiGzDecoder::new(file).read_to_string(&mut text)
    } else {
        std::io::BufReader::new(file).read_to_string(&mut text)
    }
    .with_context(|| format!("read {}", path.display()))?;
    let mut recs = Vec::new();
    for (ln, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') { continue; }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 9 || parts[2] != "transcript" { continue; }
        let start: i64 = parts[3].parse().with_context(|| format!("line {}: bad start", ln + 1))?;
        let end: i64 = parts[4].parse().with_context(|| format!("line {}: bad end", ln + 1))?;
        let attrs = parts[8];
        let id = gtf_attr(attrs, "transcript_id")
            .ok_or_else(|| anyhow::anyhow!("line {}: missing transcript_id", ln + 1))?.to_string();
        let gene_id = gtf_attr(attrs, "gene_id").unwrap_or("").to_string();
        let gene_name = gtf_attr(attrs, "gene_name").unwrap_or("").to_string();
        recs.push(GtfRec { chrom: parts[0].to_string(), start, end, strand: parts[6].chars().next().unwrap_or('+'), id, gene_id, gene_name });
    }
    Ok(recs)
}

fn read_chrom_sizes(path: &PathBuf) -> Result<Vec<(String, u64)>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
    let mut out = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') { continue; }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 2 { continue; }
        let chrom = parts[0].to_string();
        let len: u64 = parts[1].parse().with_context(|| format!("bad length for {}", chrom))?;
        out.push((chrom, len));
    }
    if out.is_empty() { bail!("no contigs in chrom sizes"); }
    Ok(out)
}

/// One window per transcript (SnapATAC2 make_gene_matrix semantics): 0-based half-open
/// `[start, end)`, not clipped to chromosome length. `col` is the output column.
struct Window { chrom: String, start: u64, end: u64, col: usize }

/// Output columns: unique gene_name (gene_id if absent) in order of first transcript, or one
/// column per transcript with `--id-type transcript`.
struct Features { names: Vec<String>, gene_names: Vec<String>, gene_ids: Vec<String>, chrom: Vec<String>, start: Vec<u64>, end: Vec<u64>, strand: Vec<char> }

fn build_windows(recs: Vec<GtfRec>, id_type: &IdType, upstream: u64, downstream: u64, exclude_gene_body: bool) -> (Vec<Window>, Features) {
    let mut f = Features { names: vec![], gene_names: vec![], gene_ids: vec![], chrom: vec![], start: vec![], end: vec![], strand: vec![] };
    let mut col_of: HashMap<String, usize> = HashMap::new();
    let mut wins = Vec::with_capacity(recs.len());
    for r in recs {
        let left = r.start - 1;
        let right = r.end - 1;
        let (up, down) = (upstream as i64, downstream as i64);
        let (ws, we) = if r.strand == '-' {
            ((if exclude_gene_body { right } else { left }) - down, right + up)
        } else {
            (left - up, down + if exclude_gene_body { left } else { right })
        };
        let (ws, we) = (ws.max(0) as u64, we.max(0) as u64);
        let key = if *id_type == IdType::Transcript { r.id.clone() }
            else if r.gene_name.is_empty() { r.gene_id.clone() } else { r.gene_name.clone() };
        let col = *col_of.entry(key.clone()).or_insert_with(|| {
            f.names.push(key);
            f.gene_names.push(r.gene_name.clone());
            f.gene_ids.push(r.gene_id.clone());
            f.chrom.push(r.chrom.clone());
            f.start.push(ws);
            f.end.push(we);
            f.strand.push(r.strand);
            f.names.len() - 1
        });
        f.start[col] = f.start[col].min(ws);
        f.end[col] = f.end[col].max(we);
        wins.push(Window { chrom: r.chrom, start: ws, end: we, col });
    }
    (wins, f)
}

/// Paired-insertion counting: a fragment adds 1 to every window containing at least one of its two
/// insertions; a gene takes the maximum over its transcript windows (SnapATAC2).
fn count_gene_matrix(
    frag_path: &PathBuf,
    barcodes: &[String],
    wins: &[Window],
    n_cols: usize,
) -> Result<CsrMatrix<u32>> {
    use rayon::prelude::*;
    let n_cells = barcodes.len();
    let barcode_to_row: HashMap<_, _> = barcodes.iter().enumerate().map(|(i, b)| (b.as_str(), i)).collect();

    // windows per chrom sorted by start, with running max of ends for early stop
    let mut by_chrom: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, w) in wins.iter().enumerate() {
        by_chrom.entry(w.chrom.as_str()).or_default().push(i);
    }
    for v in by_chrom.values_mut() { v.sort_by_key(|&i| wins[i].start); }
    let prefix_max: HashMap<&str, Vec<u64>> = by_chrom.iter().map(|(c, v)| {
        let mut m = 0; (*c, v.iter().map(|&i| { m = m.max(wins[i].end); m }).collect())
    }).collect();

    let file = std::fs::File::open(frag_path).with_context(|| format!("open {}", frag_path.display()))?;
    let mut frags: HashMap<String, Vec<(usize, u64, u64)>> = HashMap::new();
    for line in std::io::BufReader::new(flate2::read::MultiGzDecoder::new(file)).lines() {
        let line = line?;
        if line.starts_with('#') { continue; }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < MIN_FRAG_COLS { bail!("{}: fragment line has {} columns, need {}", frag_path.display(), parts.len(), MIN_FRAG_COLS); }
        if !by_chrom.contains_key(parts[0]) { continue; }
        let (Ok(start), Ok(end)) = (parts[1].parse::<u64>(), parts[2].parse::<u64>()) else { continue; };
        if let Some(&row) = barcode_to_row.get(parts[3]) {
            frags.entry(parts[0].to_string()).or_default().push((row, start, end));
        }
    }

    // per chrom: (row, window) hit counts
    let hits: Vec<Vec<(usize, usize, u32)>> = frags.par_iter().map(|(chrom, fr)| {
        let order = &by_chrom[chrom.as_str()];
        let pmax = &prefix_max[chrom.as_str()];
        let mut raw: Vec<(usize, usize)> = Vec::new();
        let mut hit: Vec<usize> = Vec::new();
        for &(row, s, e) in fr {
            hit.clear();
            for pos in [s, e.saturating_sub(1)] {
                let mut k = order.partition_point(|&i| wins[i].start <= pos);
                while k > 0 && pmax[k - 1] > pos {
                    k -= 1;
                    if wins[order[k]].end > pos { hit.push(order[k]); }
                }
            }
            hit.sort_unstable();
            hit.dedup();
            raw.extend(hit.iter().map(|&w| (row, w)));
        }
        raw.sort_unstable();
        let mut out: Vec<(usize, usize, u32)> = Vec::new();
        for (row, w) in raw {
            match out.last_mut() {
                Some(l) if l.0 == row && l.1 == w => l.2 += 1,
                _ => out.push((row, w, 1)),
            }
        }
        out
    }).collect();

    // gene value = max over its windows (windows of one gene may span chroms/duplicates)
    let mut per_row: Vec<HashMap<usize, u32>> = vec![HashMap::new(); n_cells];
    let mut win_sum: HashMap<(usize, usize), u32> = HashMap::new();
    for chunk in hits {
        for (row, w, c) in chunk { *win_sum.entry((row, w)).or_insert(0) += c; }
    }
    for ((row, w), c) in win_sum {
        let e = per_row[row].entry(wins[w].col).or_insert(0);
        *e = (*e).max(c);
    }

    let mut row_offsets = vec![0usize; n_cells + 1];
    let mut col_indices = Vec::new();
    let mut values = Vec::new();
    for (i, m) in per_row.into_iter().enumerate() {
        let mut v: Vec<(usize, u32)> = m.into_iter().collect();
        v.sort_unstable();
        for (c, x) in v { col_indices.push(c); values.push(x); }
        row_offsets[i + 1] = col_indices.len();
    }
    CsrMatrix::try_from_csr_data(n_cells, n_cols, row_offsets, col_indices, values)
        .map_err(|e| anyhow::anyhow!("CSR build failed: {e}"))
}

fn main() -> Result<()> {
    let args = Args::parse();
    let v = Verbosity::new("cellGeneMatrix-atac", args.verbose.count);
    rayon::ThreadPoolBuilder::new().num_threads(args.threads).build_global()?;

    // --chrom-sizes is only validated (readable, well-formed); counting no longer restricts to these contigs
    read_chrom_sizes(&args.chrom_sizes)?;
    // all genes get a column, also those on contigs without fragments: matches SnapATAC2 make_gene_matrix
    let recs: Vec<GtfRec> = read_gtf(&args.genes)?;
    v.lap("read genes");
    let (wins, feats) = build_windows(recs, &args.id_type, args.upstream, args.downstream, args.exclude_gene_body);
    let n_genes = feats.names.len();
    let Features { names: var_names, gene_names, gene_ids, chrom: gene_chroms, start: gene_starts, end: gene_ends, strand: gene_strands } = feats;

    if args.input.extension().and_then(|s| s.to_str()) != Some("gz") {
        bail!("{}: expects a gzipped fragments file (*.tsv.gz)", args.input.display());
    }
    // barcodes in first-seen order: deterministic row order
    let mut barcodes: Vec<String> = Vec::new();
    if v.enabled(Level::High) {
        v.high(format_args!("input {}: {} bytes", args.input.display(), std::fs::metadata(&args.input)?.len()));
    }
    let mut seen: HashSet<String> = HashSet::new();
    let file = std::fs::File::open(&args.input).with_context(|| format!("open {}", args.input.display()))?;
    for line in std::io::BufReader::new(flate2::read::MultiGzDecoder::new(file)).lines() {
        let line = line?;
        if line.starts_with('#') { continue; }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < MIN_FRAG_COLS { bail!("{}: fragment line has {} columns, need {}", args.input.display(), parts.len(), MIN_FRAG_COLS); }
        if seen.insert(parts[3].to_string()) { barcodes.push(parts[3].to_string()); }
    }

    let mat = count_gene_matrix(&args.input, &barcodes, &wins, n_genes)?;
    v.lap("count fragments");
    let nnz = mat.nnz();

    celltools_graph::store::prepare_output(&args.output)?;
    let adata: AnnData<Zarr> = AnnData::new(&args.output)?;
    adata.set_x(ArrayData::from(DynCsrMatrix::from(mat)))?;
    adata.set_obs_names(DataFrameIndex::from(barcodes.clone()))?;
    adata.set_var_names(DataFrameIndex::from(var_names))?;

    let var = DataFrame::new(n_genes, vec![
        Series::new("gene_id".into(), gene_ids).into(),
        Series::new("gene_name".into(), gene_names).into(),
        Series::new("chrom".into(), gene_chroms).into(),
        Series::new("start".into(), gene_starts).into(),
        Series::new("end".into(), gene_ends).into(),
        Series::new("strand".into(), gene_strands.iter().map(|c| c.to_string()).collect::<Vec<_>>()).into(),
    ])?;
    adata.set_var(var)?;

    let tool_version = env!("CARGO_PKG_VERSION");
    let uns = adata.uns();
    uns.add("standard", "snapatac2".to_string())?;
    uns.add("upstream", args.upstream)?;
    uns.add("downstream", args.downstream)?;
    uns.add("include_gene_body", !args.exclude_gene_body)?;
    uns.add("source", args.input.to_string_lossy().to_string())?;
    uns.add("tool", "cellGeneMatrix-atac".to_string())?;
    uns.add("tool_version", tool_version.to_string())?;
    uns.add("feature_set", "gene".to_string())?;
    adata.close()?;
    v.lap("write store");

    eprintln!("cellGeneMatrix-atac: {} cells x {} genes, {} nonzeros", barcodes.len(), n_genes, nnz);
    Ok(())
}

#[cfg(test)]
mod test_util;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_util::{tmpdir, write_gz, write_text};

    fn rec(chrom: &str, start: i64, end: i64, strand: char, id: &str, gene_id: &str, gene_name: &str) -> GtfRec {
        GtfRec { chrom: chrom.into(), start, end, strand, id: id.into(), gene_id: gene_id.into(), gene_name: gene_name.into() }
    }

    #[test]
    fn gtf_attr_matches_whole_keys_only() {
        let a = r#"gene_id "G1"; transcript_id "T1"; gene_name "Foo""#;
        assert_eq!(gtf_attr(a, "gene_id"), Some("G1"));
        assert_eq!(gtf_attr(a, "transcript_id"), Some("T1"));
        assert_eq!(gtf_attr(a, "gene_name"), Some("Foo"));
        assert_eq!(gtf_attr(a, "gene_biotype"), None);
        // a longer key that merely ends in the wanted one is not a match
        assert_eq!(gtf_attr(r#"xgene_id "G9""#, "gene_id"), None);
        // unquoted value
        assert_eq!(gtf_attr("gene_id G1", "gene_id"), None);
    }

    #[test]
    fn read_gtf_keeps_transcripts_only_and_reads_plain_and_gzip() {
        let d = tmpdir("gm_gtf");
        let body = "#comment\n\
            chr1\tsrc\tgene\t1\t5000\t.\t+\t.\tgene_id \"G1\";\n\
            chr1\tsrc\ttranscript\t1001\t2000\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"A\";\n\
            chr1\tsrc\texon\t1001\t1500\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n";
        let (plain, gz) = (d.join("a.gtf"), d.join("a.gtf.gz"));
        write_text(&plain, body);
        write_gz(&gz, body);
        for p in [plain, gz] {
            let r = read_gtf(&p).unwrap();
            assert_eq!(r.len(), 1);
            assert_eq!((r[0].start, r[0].end, r[0].strand), (1001, 2000, '-'));
            assert_eq!((r[0].id.as_str(), r[0].gene_id.as_str(), r[0].gene_name.as_str()), ("T1", "G1", "A"));
        }
    }

    #[test]
    fn read_gtf_reports_line_numbers_for_missing_id_and_bad_coordinates() {
        let d = tmpdir("gm_gtf_bad");
        let p = d.join("noid.gtf");
        write_text(&p, "chr1\ts\ttranscript\t1\t10\t.\t+\t.\tgene_id \"G1\";\n");
        let e = read_gtf(&p).unwrap_err();
        assert!(format!("{e:#}").contains("line 1: missing transcript_id"), "{e:#}");
        let p = d.join("badstart.gtf");
        write_text(&p, "# c\nchr1\ts\ttranscript\tx\t10\t.\t+\t.\ttranscript_id \"T\";\n");
        let e = read_gtf(&p).unwrap_err();
        assert!(format!("{e:#}").contains("line 2: bad start"), "{e:#}");
    }

    #[test]
    fn read_chrom_sizes_parses_and_rejects_empty_or_bad_length() {
        let d = tmpdir("gm_sizes");
        let p = d.join("ok.sizes");
        write_text(&p, "# x\nchr1\t1000\n\nchr2\t500\textra\n");
        assert_eq!(read_chrom_sizes(&p).unwrap(), vec![("chr1".to_string(), 1000), ("chr2".to_string(), 500)]);
        let p = d.join("empty.sizes");
        write_text(&p, "# nothing\n");
        assert!(format!("{:#}", read_chrom_sizes(&p).unwrap_err()).contains("no contigs"));
        let p = d.join("bad.sizes");
        write_text(&p, "chr1\tabc\n");
        assert!(format!("{:#}", read_chrom_sizes(&p).unwrap_err()).contains("bad length for chr1"));
    }

    #[test]
    fn build_windows_follow_strand_flanks_and_gene_body_flag() {
        let recs = || vec![rec("chr1", 1001, 2000, '+', "T1", "G1", "A"), rec("chr1", 5001, 6000, '-', "T2", "G2", "B")];
        // 0-based half-open: plus [left-up, right+down], minus [left-down, right+up]; left = start-1, right = end-1
        let (w, f) = build_windows(recs(), &IdType::Gene, 100, 0, false);
        assert_eq!((w[0].start, w[0].end), (900, 1999));
        assert_eq!((w[1].start, w[1].end), (5000, 6099));
        assert_eq!(f.names, vec!["A", "B"]);
        // without the gene body the window is the upstream flank only
        let (w, _) = build_windows(recs(), &IdType::Gene, 100, 0, true);
        assert_eq!((w[0].start, w[0].end), (900, 1000));
        assert_eq!((w[1].start, w[1].end), (5999, 6099));
    }

    #[test]
    fn build_windows_clamp_at_zero_and_merge_transcripts_of_one_gene() {
        let recs = || {
            vec![
                rec("chr1", 51, 300, '+', "T1", "G1", "A"),
                rec("chr1", 401, 900, '+', "T2", "G1", "A"),
                rec("chr1", 1001, 1100, '+', "T3", "G3", ""), // no gene_name: column named by gene_id
            ]
        };
        let (w, f) = build_windows(recs(), &IdType::Gene, 100, 0, false);
        assert_eq!(w[0].start, 0); // 50 - 100 clamped
        assert_eq!((w[0].col, w[1].col, w[2].col), (0, 0, 1));
        assert_eq!(f.names, vec!["A", "G3"]);
        // the gene's feature span covers both transcripts
        assert_eq!((f.start[0], f.end[0]), (0, 899));
        // per-transcript columns instead
        let (_, f) = build_windows(recs(), &IdType::Transcript, 100, 0, false);
        assert_eq!(f.names, vec!["T1", "T2", "T3"]);
    }

    #[test]
    fn gene_matrix_takes_the_max_over_transcript_windows_and_ignores_unknowns() {
        let d = tmpdir("gm_count");
        let f = d.join("frags.tsv.gz");
        write_gz(
            &f,
            "# header\n\
             chr1\t120\t180\tAAA\t1\n\
             chr1\t110\t190\tAAA\t1\n\
             chr1\t520\t580\tAAA\t1\n\
             chr1\t400\t450\tBBB\t1\n\
             chr1\t120\t180\tZZZ\t1\n\
             chr9\t120\t180\tAAA\t1\n",
        );
        // gene 0: [100,200); gene 1: transcripts [150,300) and [500,600)
        let wins = vec![
            Window { chrom: "chr1".into(), start: 100, end: 200, col: 0 },
            Window { chrom: "chr1".into(), start: 150, end: 300, col: 1 },
            Window { chrom: "chr1".into(), start: 500, end: 600, col: 1 },
        ];
        let bcs = vec!["AAA".to_string(), "BBB".to_string()];
        let m = count_gene_matrix(&f, &bcs, &wins, 2).unwrap();
        let got: Vec<(usize, usize, u32)> = m.triplet_iter().map(|(r, c, v)| (r, c, *v)).collect();
        // AAA: gene0 hit by two fragments; gene1 window1 by two (179 and 189), window2 by one: max 2, not the sum 3
        assert_eq!(got, vec![(0, 0, 2), (0, 1, 2)]);
        assert_eq!((m.nrows(), m.ncols()), (2, 2));
    }

    #[test]
    fn gene_matrix_rejects_fragment_lines_with_too_few_columns() {
        let d = tmpdir("gm_short");
        let f = d.join("frags.tsv.gz");
        write_gz(&f, "chr1\t120\t180\tAAA\n");
        let wins = vec![Window { chrom: "chr1".into(), start: 100, end: 200, col: 0 }];
        let e = count_gene_matrix(&f, &["AAA".to_string()], &wins, 1).unwrap_err();
        assert!(format!("{e:#}").contains("fragment line has 4 columns, need 5"), "{e:#}");
    }
}
