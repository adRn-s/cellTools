use anndata::{AnnData, AnnDataOp, ArrayData, ElemCollectionOp};
use anndata::data::{DataFrameIndex, DynCsrMatrix};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::{Parser, ValueEnum};
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{DataFrame, NamedFrom, Series};
use std::collections::HashMap;
use std::io::{BufRead, Read};
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "scGeneMatrix",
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
    #[arg(short = 'p', long = "threads", default_value = "4")]
    threads: usize,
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

struct GtfRec { chrom: String, start: i64, end: i64, strand: char, gene_id: String, gene_name: String }

fn read_gtf(path: &PathBuf, id_type: IdType) -> Result<Vec<GtfRec>> {
    let mut text = String::new();
    let file = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    if path.extension().is_some_and(|e| e == "gz") {
        flate2::read::MultiGzDecoder::new(file).read_to_string(&mut text)
    } else {
        std::io::BufReader::new(file).read_to_string(&mut text)
    }
    .with_context(|| format!("read {}", path.display()))?;
    let mut recs = Vec::new();
    let feature_type = if id_type == IdType::Gene { "gene" } else { "transcript" };
    let id_key = if id_type == IdType::Gene { "gene_id" } else { "transcript_id" };
    for (ln, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') { continue; }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 9 { continue; }
        if parts[2] != feature_type { continue; }
        let chrom = parts[0].to_string();
        let start: i64 = parts[3].parse().with_context(|| format!("line {}: bad start", ln + 1))?;
        let end: i64 = parts[4].parse().with_context(|| format!("line {}: bad end", ln + 1))?;
        let strand = parts[6].chars().next().unwrap_or('+');
        let attrs = parts[8];
        let gene_id = gtf_attr(attrs, id_key)
            .ok_or_else(|| anyhow::anyhow!("line {}: missing {}", ln + 1, id_key))?
            .to_string();
        let gene_name = gtf_attr(attrs, "gene_name").unwrap_or("").to_string();
        recs.push(GtfRec { chrom, start, end, strand, gene_id, gene_name });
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

fn read_barcodes(path: &PathBuf) -> Result<Vec<String>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
    let mut out = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') { continue; }
        out.push(line.to_string());
    }
    if out.is_empty() { bail!("barcode whitelist is empty"); }
    Ok(out)
}

struct GeneFeat { chrom: String, start: u64, end: u64, gene_id: String, gene_name: String, strand: char }

fn build_gene_features(
    recs: Vec<GtfRec>,
    chrom_sizes: &[(String, u64)],
    upstream: u64,
    downstream: u64,
    exclude_gene_body: bool,
) -> Result<Vec<GeneFeat>> {
    let chrom_len: HashMap<String, u64> = chrom_sizes.iter().cloned().collect();
    let mut feats = Vec::new();
    for r in recs {
        let Some(&clen) = chrom_len.get(&r.chrom) else { continue; };
        let (ws, we) = if r.strand == '+' {
            let ws = (r.start as i64 - upstream as i64).max(1) as u64;
            let we = (r.end as u64 + downstream).min(clen);
            (ws, we)
        } else {
            let ws = (r.start as i64 - downstream as i64).max(1) as u64;
            let we = (r.end as u64 + upstream).min(clen);
            (ws, we)
        };
        if ws >= we { continue; }
        if !exclude_gene_body {
            feats.push(GeneFeat { chrom: r.chrom, start: ws, end: we, gene_id: r.gene_id, gene_name: r.gene_name, strand: r.strand });
        } else {
            let body_s = r.start as u64;
            let body_e = r.end as u64;
            if ws < body_s {
                feats.push(GeneFeat { chrom: r.chrom.clone(), start: ws, end: body_s, gene_id: r.gene_id.clone(), gene_name: r.gene_name.clone(), strand: r.strand });
            }
            if body_e < we {
                feats.push(GeneFeat { chrom: r.chrom, start: body_e, end: we, gene_id: r.gene_id, gene_name: r.gene_name, strand: r.strand });
            }
        }
    }
    Ok(feats)
}

fn count_gene_matrix(
    frag_path: &PathBuf,
    chrom_sizes: &[(String, u64)],
    barcodes: &[String],
    genes: &[GeneFeat],
    threads: usize,
) -> Result<CsrMatrix<u32>> {
    let n_cells = barcodes.len();
    let n_genes = genes.len();
    let barcode_to_row: HashMap<_, _> = barcodes.iter().enumerate().map(|(i, b)| (b.as_str(), i)).collect();
    let chrom_to_genes: HashMap<String, Vec<(usize, &GeneFeat)>> = genes
        .iter()
        .enumerate()
        .fold(HashMap::new(), |mut acc, (i, g)| {
            acc.entry(g.chrom.clone()).or_default().push((i, g));
            acc
        });
    let chrom_order: Vec<String> = chrom_sizes.iter().map(|(c, _)| c.clone()).collect();

    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
    let frags = pool.install(|| {
        let file = std::fs::File::open(frag_path).with_context(|| format!("open {}", frag_path.display()))?;
        let reader = flate2::read::MultiGzDecoder::new(file);
        let mut chrom_bufs: HashMap<String, Vec<(usize, u64, u64)>> = HashMap::new();
        for line in std::io::BufReader::new(reader).lines() {
            let line = line?;
            if line.starts_with('#') { continue; }
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() < 5 { continue; }
            let chrom = parts[0].to_string();
            let start: u64 = parts[1].parse().ok().unwrap_or(0);
            let end: u64 = parts[2].parse().ok().unwrap_or(0);
            let barcode = parts[3];
            if let Some(&row) = barcode_to_row.get(barcode) {
                chrom_bufs.entry(chrom).or_default().push((row, start, end));
            }
        }
        Ok::<_, anyhow::Error>(chrom_bufs)
    })?;

    let mut all_rows: Vec<Vec<(usize, u32)>> = vec![Vec::new(); n_cells];
    for chrom in chrom_order {
        let Some(frags_chrom) = frags.get(&chrom) else { continue; };
        let Some(genes_chrom) = chrom_to_genes.get(&chrom) else { continue; };
        for (gene_idx, g) in genes_chrom {
            let ws = g.start;
            let we = g.end;
            for &(cell_row, f_start, f_end) in frags_chrom {
                let insert1 = f_start;
                let insert2 = f_end.saturating_sub(1);
                if insert1 >= ws && insert1 < we {
                    all_rows[cell_row].push((*gene_idx, 1));
                }
                if insert2 >= ws && insert2 < we && insert2 != insert1 {
                    all_rows[cell_row].push((*gene_idx, 1));
                }
            }
        }
    }

    for row in &mut all_rows {
        row.sort_unstable_by_key(|(c, _)| *c);
        let mut merged: Vec<(usize, u32)> = Vec::new();
        for (c, v) in row.drain(..) {
            if let Some(last) = merged.last_mut() {
                if last.0 == c {
                    last.1 += v;
                    continue;
                }
            }
            merged.push((c, v));
        }
        *row = merged;
    }

    let mut row_offsets = vec![0; n_cells + 1];
    for (i, row) in all_rows.iter().enumerate() {
        row_offsets[i + 1] = row_offsets[i] + row.len();
    }
    let nnz = row_offsets[n_cells];
    let mut col_indices = Vec::with_capacity(nnz);
    let mut values = Vec::with_capacity(nnz);
    for row in all_rows {
        for (c, v) in row {
            col_indices.push(c);
            values.push(v);
        }
    }

    let mat = CsrMatrix::try_from_csr_data(n_cells, n_genes, row_offsets, col_indices, values)
        .map_err(|e| anyhow::anyhow!("CSR build failed: {e}"))?;
    Ok(mat)
}

fn main() -> Result<()> {
    let args = Args::parse();
    rayon::ThreadPoolBuilder::new().num_threads(args.threads).build_global()?;

    let chrom_sizes = read_chrom_sizes(&args.chrom_sizes)?;
    let recs = read_gtf(&args.genes, args.id_type.clone())?;
    let genes = build_gene_features(recs, &chrom_sizes, args.upstream, args.downstream, args.exclude_gene_body)?;
    let n_genes = genes.len();
    let gene_ids: Vec<String> = genes.iter().map(|g| g.gene_id.clone()).collect();
    let gene_names: Vec<String> = genes.iter().map(|g| g.gene_name.clone()).collect();
    let gene_chroms: Vec<String> = genes.iter().map(|g| g.chrom.clone()).collect();
    let gene_starts: Vec<u64> = genes.iter().map(|g| g.start).collect();
    let gene_ends: Vec<u64> = genes.iter().map(|g| g.end).collect();
    let gene_strands: Vec<char> = genes.iter().map(|g| g.strand).collect();

    let barcodes: Vec<String> = if args.input.extension().and_then(|s| s.to_str()) == Some("tsv") {
        read_barcodes(&args.input)?
    } else {
        let file = std::fs::File::open(&args.input).with_context(|| format!("open {}", args.input.display()))?;
        let mut seen = HashMap::new();
        for line in std::io::BufReader::new(flate2::read::MultiGzDecoder::new(file)).lines() {
            let line = line?;
            if line.starts_with('#') { continue; }
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() < 4 { continue; }
            seen.insert(parts[3].to_string(), ());
        }
        seen.keys().cloned().collect()
    };

    let mat = count_gene_matrix(&args.input, &chrom_sizes, &barcodes, &genes, args.threads)?;

    let _ = std::fs::remove_dir_all(&args.output);
    let adata: AnnData<Zarr> = AnnData::new(&args.output)?;
    let mat_for_write = mat.clone();
    adata.set_x(ArrayData::from(DynCsrMatrix::from(mat_for_write)))?;
    adata.set_obs_names(DataFrameIndex::from(barcodes.clone()))?;
    adata.set_var_names(DataFrameIndex::from(gene_ids.clone()))?;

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
    uns.add("tool", "scGeneMatrix".to_string())?;
    uns.add("tool_version", tool_version.to_string())?;
    uns.add("feature_set", "gene".to_string())?;
    adata.close()?;

    eprintln!("scGeneMatrix: {} cells x {} genes, {} nonzeros", barcodes.len(), n_genes, mat.nnz());
    Ok(())
}