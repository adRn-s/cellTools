//! cellRNA-rs: gene filter → normalize → HVG (default seurat_v3-style, see `hvg.rs`) → scale → PCA, written to an AnnData zarr.
//! Cell QC is a separate step: cellQC-rna-rs writes the store (counts + `pass_qc`) this tool reads; a 10x h5 plus
//! a TSV (`--qc`) also works.

use anndata::data::{DataFrameIndex, DynCsrMatrix};
use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use celltools_graph::verbosity::{Verbosity, VerbosityArg};
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{DataFrame, NamedFrom, Series};
use celltools_graph::hvg;
use celltools_graph::rna_core::{pca, read_gex, read_qc_store, scale_columns};
use std::collections::HashMap;
use celltools_graph::decisions::Decisions;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "cellRNA", about = "Gene filter, normalization, HVG and PCA on a count matrix (run cellQC-rna first)")]
struct Args {
    #[arg(short, long, help = "the zarr store that cellQC-rna wrote (counts + pass_qc), or a count matrix (10x .h5, h5ad, loom, MTX, dense csv/tsv) with --qc")]
    input: PathBuf,
    #[arg(short, long, help = "output AnnData zarr")]
    output: PathBuf,
    /// Only with a count matrix input: the TSV of cellQC-rna --table for that matrix (columns barcode, pct_counts_mt,
    /// pass_qc). Every barcode of the matrix must be in it. A cellQC-rna store carries its own gate instead.
    #[arg(long)]
    qc: Option<PathBuf>,
    #[arg(long, default_value_t = 3)]
    min_cells: usize,
    #[arg(long, default_value_t = 1e4)]
    target_sum: f64,
    /// Number of highly variable genes (top n of the HVG score; ignored in --hvg-min-* cutoff mode).
    #[arg(long, default_value_t = 2000)]
    n_hvg: usize,
    #[command(flatten)]
    hvg: hvg::HvgArgs,
    /// PCA input: scaled log-normalized HVGs (default), or analytic Pearson residuals of the HVG
    /// counts (centered, clipped at sqrt(n_cells); --scale-max is then unused). X stays log-normalized.
    #[arg(long, value_enum, default_value = "scaled_log1p")]
    pca_input: hvg::PcaInput,
    /// --pca-input pearson_residuals: negative-binomial overdispersion theta.
    #[arg(long, default_value_t = 100.0)]
    pca_theta: f64,
    #[arg(long, default_value_t = 50)]
    n_pcs: usize,
    #[arg(long, default_value_t = 10.0)]
    scale_max: f64,
    /// Choose how many of the `--n-pcs` PCs to use downstream: none (default), elbow, asymptote
    /// (first PC within 0.1 of the scree plateau, at least 3; stored in `uns/pca_n_pcs_asymptote`,
    /// `--n-dims auto-asymptote` downstream), jackstraw or both (elbow + jackstraw). `X_pca` always keeps all `--n-pcs` columns; the choice goes to
    /// `uns/pca_n_pcs_elbow` / `uns/pca_n_pcs_jackstraw` and `<output>.pca_stats.tsv`, and
    /// cellNeighbors/cellEval/cellWNN pick it up with `--n-dims auto-elbow|auto-jackstraw`.
    /// The elbow is the maximum distance to the chord of the singular-value curve over the
    /// `--n-pcs` fitted PCs (so it depends on that window); JackStraw keeps the leading PCs with
    /// KS p < `--jackstraw-alpha`.
    #[arg(long, default_value = "none", value_parser = ["none", "elbow", "asymptote", "jackstraw", "both"])]
    select_pcs: String,
    /// JackStraw: number of permutation replicates.
    #[arg(long, default_value_t = 100)]
    jackstraw_replicates: usize,
    /// JackStraw: fraction of the HVGs permuted in each replicate.
    #[arg(long, default_value_t = 0.05)]
    jackstraw_prop: f64,
    /// JackStraw: per-PC significance cut-off.
    #[arg(long, default_value_t = 0.05)]
    jackstraw_alpha: f64,
    #[arg(long, env = "CELLTOOLS_SEED", default_value = "0", value_parser = celltools_graph::seed::parse)]
    seed: u64,
    #[arg(short = 'p', long, default_value_t = 16)]
    threads: usize,
    /// Also write `<output stem>.removed.zarr` with the cells that fail the QC gate: raw counts
    /// (in `X` and `layers/counts`), the kept-gene `var`, and `obs` QC metrics with `pass_qc` = false.
    /// No normalization, HVG or PCA (fitted on the kept cells only).
    #[arg(long)]
    write_removed: bool,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellRNA: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellRNA", a.verbose.count);
    let hvg_spec = a.hvg.resolve()?;
    faer::set_global_parallelism(faer::Par::rayon(a.threads));
    if a.output == a.input {
        bail!("--output must differ from --input");
    }
    // 1. Counts (Gene Expression only) and the cell gate: from a count matrix plus a cellQC-rna TSV (--qc), or from the cellQC-rna store.
    let is_store = a.input.is_dir() && (a.input.join("zarr.json").exists() || a.input.join(".zgroup").exists());
    let (m, pct_mt, pass_cell) = if let Some(qc) = &a.qc {
        if is_store {
            bail!("--qc goes with a count matrix input; a cellQC-rna store carries its own pass_qc");
        }
        let m = read_gex(&a.input)?;
        let (pct_mt, pass) = read_qc_table(qc, &m.barcodes)?;
        (m, pct_mt, pass)
    } else if is_store {
        read_qc_store(&a.input)?
    } else {
        bail!("a count matrix input needs --qc <table> (cellQC-rna --table); or give the store cellQC-rna wrote");
    };
    v.high(format_args!("input: {} cells x {} genes", m.counts.nrows(), m.gene_names.len()));
    v.lap("read input and QC table");
    let (counts, gene_ids, gene_names) = (m.counts, m.gene_ids, m.gene_names);
    let n_cells_in = counts.nrows();

    // 2. Per-cell metrics (totals feed the normalization), cell gate from the cellQC-rna table, then gene filter.
    let mut total = vec![0f64; n_cells_in];
    let mut n_genes = vec![0usize; n_cells_in];
    for (c, row) in counts.row_iter().enumerate() {
        for &v in row.values() {
            total[c] += v as f64;
            n_genes[c] += 1;
        }
    }

    let kept_cells: Vec<usize> = (0..n_cells_in).filter(|&c| pass_cell[c]).collect();
    if kept_cells.is_empty() {
        eprintln!("cellRNA: no cells pass QC (pass_qc is false for every cell of {})", a.input.display());
        std::process::exit(2);
    }
    v.medium(format_args!("cells: {} in, {} pass QC", counts.nrows(), kept_cells.len()));
    v.medium(format_args!("seed = {}", a.seed));

    // Gene filter: cells expressing the gene among passing cells.
    let mut gene_ncells = vec![0usize; gene_ids.len()];
    for &c in &kept_cells {
        for &g in counts.row(c).col_indices() {
            gene_ncells[g] += 1;
        }
    }
    let keep_gene: Vec<bool> = gene_ncells.iter().map(|&n| n >= a.min_cells).collect();
    let kept_genes: Vec<usize> = (0..gene_ids.len()).filter(|&g| keep_gene[g]).collect();
    let mut gene_new = vec![usize::MAX; gene_ids.len()];
    for (new, &old) in kept_genes.iter().enumerate() {
        gene_new[old] = new;
    }
    v.medium(format_args!("genes: {} in, {} kept (in at least {} passing cells)", gene_ids.len(), kept_genes.len(), a.min_cells));
    v.lap("gene filter");

    // Dense-ish working set: raw counts restricted to kept cells × kept genes.
    let (n, g) = (kept_cells.len(), kept_genes.len());
    let mut raw_rows: Vec<Vec<(usize, f32)>> = Vec::with_capacity(n);
    for &c in &kept_cells {
        let row = counts.row(c);
        let mut r: Vec<(usize, f32)> = row
            .col_indices()
            .iter()
            .zip(row.values())
            .filter(|(&gi, _)| keep_gene[gi])
            .map(|(&gi, &v)| (gene_new[gi], v as f32))
            .collect();
        r.sort_by_key(|x| x.0);
        raw_rows.push(r);
    }
    let cell_total: Vec<f64> = kept_cells.iter().map(|&c| total[c]).collect();

    // 3. Normalize: log1p(counts / total * target_sum).
    let norm_rows: Vec<Vec<(usize, f32)>> = raw_rows
        .iter()
        .zip(&cell_total)
        .map(|(r, &t)| {
            r.iter()
                .map(|&(j, v)| (j, ((v as f64 / t * a.target_sum).ln_1p()) as f32))
                .collect()
        })
        .collect();
    v.lap("normalize");

    // 4. HVG selection (default: loess_variance = seurat_v3 on counts; see --hvg-preset).
    let stats = hvg::gene_stats(&raw_rows, g);
    let batch = match &hvg_spec.batch_file {
        Some(f) => Some(hvg::read_batch_file(f, &kept_barcodes(&m.barcodes, &kept_cells))?),
        None => None,
    };
    let sel = match &batch {
        Some((idx, names)) => hvg::select_batched(&hvg_spec.spec, &raw_rows, &cell_total, a.target_sum, g, a.n_hvg, a.threads, idx, names.len())?,
        None => hvg::select(&hvg_spec.spec, &raw_rows, &cell_total, a.target_sum, g, a.n_hvg, a.threads)?,
    };
    let hvg_rank = sel.rank;
    if matches!(hvg_spec.spec, hvg::Spec::BinnedDispersion { cutoffs: Some(_), .. }) {
        let k = hvg_rank.iter().filter(|r| r.is_some()).count();
        eprintln!("cellRNA: cutoff mode selected {k} HVGs (PCA cost grows with the square of this; cap it with --hvg-max-genes)");
    }
    let hvg_idx: Vec<usize> = (0..g).filter(|&j| hvg_rank[j].is_some()).collect();
    let n_hvg = hvg_idx.len();
    if n_hvg < 2 || a.n_pcs >= n.min(n_hvg) {
        bail!("n_pcs ({}) must be < min(n_cells, n_hvg) = {}", a.n_pcs, n.min(n_hvg));
    }
    v.medium(format_args!("HVG: {n_hvg} genes selected"));
    v.lap("HVG selection");

    // 5. Scale HVG columns: zero mean, unit variance (ddof=1), clip at scale_max.
    let mut hv_col = vec![0usize; g];
    for (new, &old) in hvg_idx.iter().enumerate() {
        hv_col[old] = new;
    }
    let mut dense = Mat::<f32>::zeros(n, n_hvg);
    for (i, r) in norm_rows.iter().enumerate() {
        for &(j, v) in r {
            if hv_col[j] != usize::MAX && hvg_rank[j].is_some() {
                dense[(i, hv_col[j])] = v;
            }
        }
    }
    if a.pca_input == hvg::PcaInput::PearsonResiduals {
        dense = hvg::pearson_residual_matrix(&raw_rows, &hvg_idx, a.pca_theta)?;
    } else {
        scale_columns(&mut dense, a.scale_max as f32);
    }
    v.high(format_args!("dense matrix: {n} cells x {n_hvg} HVGs"));
    v.lap("scale");

    // 6. PCA via thin SVD, svd_flip sign convention (largest-|value| entry positive per component).
    let (scores, var_ratio) = pca(&dense, a.n_pcs);
    v.medium(format_args!("PCA: {} PCs, cumulative variance ratio {:.3}", a.n_pcs, var_ratio.iter().sum::<f64>()));
    v.lap("PCA");

    // 6b. Optional choice of the number of PCs (npcs.rs). Off by default: nothing below changes.
    let pc_sel = if a.select_pcs == "none" {
        None
    } else {
        Some(select_pcs(&a, &dense, &var_ratio)?)
    };
    if let Some(s) = &pc_sel {
        v.medium(format_args!("PC choice (--select-pcs {}): elbow {:?}, asymptote {:?}, jackstraw {:?}", a.select_pcs, s.elbow, s.asymptote, s.jackstraw));
        v.lap("select PCs");
    }
    drop(dense);

    // 7. Write AnnData zarr.
    let gene_names_kept: Vec<String> = kept_genes.iter().map(|&j| gene_names[j].clone()).collect();
    let gene_ids_kept: Vec<String> = kept_genes.iter().map(|&j| gene_ids[j].clone()).collect();
    let mut csr_offsets = vec![0usize; n + 1];
    let mut cols = Vec::new();
    let mut vals = Vec::new();
    let mut raw_vals = Vec::new();
    let mut raw_cols = Vec::new();
    let mut raw_offsets = vec![0usize; n + 1];
    for (i, (nr, rr)) in norm_rows.iter().zip(&raw_rows).enumerate() {
        for &(j, v) in nr {
            cols.push(j);
            vals.push(v);
        }
        csr_offsets[i + 1] = cols.len();
        for &(j, v) in rr {
            raw_cols.push(j);
            raw_vals.push(v as u32);
        }
        raw_offsets[i + 1] = raw_cols.len();
    }
    let x = CsrMatrix::try_from_csr_data(n, g, csr_offsets, cols, vals).map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let raw = CsrMatrix::try_from_csr_data(n, g, raw_offsets, raw_cols, raw_vals).map_err(|e| anyhow::anyhow!("{e:?}"))?;

    celltools_graph::store::prepare_output(&a.output)?;
    let ad: AnnData<Zarr> = AnnData::new(&a.output).context("create zarr")?;
    ad.set_x(ArrayData::from(DynCsrMatrix::from(x)))?;
    ad.layers().add("counts", ArrayData::from(DynCsrMatrix::from(raw)))?;
    ad.set_obs_names(DataFrameIndex::from(kept_barcodes(&m.barcodes, &kept_cells)))?;
    ad.set_var_names(DataFrameIndex::from(gene_names_kept.clone()))?;
    let mut obs_cols: Vec<polars::prelude::Column> = vec![
        Series::new("total_counts".into(), cell_total.clone()).into(),
        Series::new("n_genes_by_counts".into(), kept_cells.iter().map(|&c| n_genes[c] as u64).collect::<Vec<_>>()).into(),
        Series::new("pct_counts_mt".into(), kept_cells.iter().map(|&c| pct_mt[c]).collect::<Vec<_>>()).into(),
    ];
    if let Some((idx, names)) = &batch {
        obs_cols.push(Series::new("hvg_batch".into(), idx.iter().map(|&k| names[k].clone()).collect::<Vec<String>>()).into());
    }
    ad.set_obs(DataFrame::new(n, obs_cols)?)?;
    let mut var_cols: Vec<polars::prelude::Column> = vec![
        Series::new("gene_ids".into(), gene_ids_kept.clone()).into(),
        Series::new("highly_variable".into(), hvg_rank.iter().map(|r| r.is_some()).collect::<Vec<_>>()).into(),
        Series::new("means".into(), stats.iter().map(|s| s.0).collect::<Vec<f64>>()).into(),
        Series::new("variances".into(), stats.iter().map(|s| s.1).collect::<Vec<f64>>()).into(),
    ];
    if let Some(nv) = sel.variances_norm {
        var_cols.push(Series::new("variances_norm".into(), nv).into());
    }
    for (name, vals) in sel.columns {
        var_cols.push(Series::new(name.into(), vals).into());
    }
    if let Some(nb) = sel.n_batches_selected {
        var_cols.push(Series::new("highly_variable_nbatches".into(), nb.iter().map(|&x| x as u64).collect::<Vec<_>>()).into());
    }
    var_cols.push(Series::new("highly_variable_rank".into(), hvg_rank.iter().map(|r| r.map(|x| x as f64).unwrap_or(f64::NAN)).collect::<Vec<f64>>()).into());
    ad.set_var(DataFrame::new(g, var_cols)?)?;
    ad.obsm().add("X_pca", ArrayData::from(scores))?;
    ad.uns().add("pca_variance_ratio", ArrayData::from(ndarray::Array1::from(var_ratio)))?;
    if a.pca_input == hvg::PcaInput::PearsonResiduals {
        let pi = ad.uns();
        pi.add("pca_input", "pearson_residuals".to_string())?;
        pi.add("pca_theta", a.pca_theta)?;
    }
    if hvg_spec.explicit {
        ad.uns().add("hvg", hvg::params_mapping(&hvg_spec.spec, a.n_hvg, batch.as_ref().map(|b| b.1.len())))?;
    }
    let mut dec = Decisions::new("cellRNA", "features");
    dec.diagnostic("seed", a.seed);
    dec.count("cells_in", n_cells_in);
    dec.count("cells_kept", n);
    dec.count("genes_in", gene_ids.len());
    dec.count("genes_kept", g);
    dec.count("hvg", n_hvg);
    dec.diagnostic("n_pcs", a.n_pcs);
    dec.diagnostic("select_pcs", a.select_pcs.as_str());
    let opt = |v: Option<usize>| v.map_or(serde_json::Value::Null, |x| serde_json::json!(x));
    dec.diagnostic("n_pcs_elbow", opt(pc_sel.as_ref().and_then(|s| s.elbow)));
    dec.diagnostic("n_pcs_asymptote", opt(pc_sel.as_ref().and_then(|s| s.asymptote)));
    dec.diagnostic("n_pcs_jackstraw", opt(pc_sel.as_ref().and_then(|s| s.jackstraw)));
    dec.diagnostic("pca_stats_tsv", pc_sel.as_ref().map_or(serde_json::Value::Null, |_| serde_json::json!(pca_stats_path(&a.output).display().to_string())));
    if pc_sel.as_ref().and_then(|s| s.jackstraw) == Some(0) {
        dec.warn("JackStraw: PC1 is not significant; downstream --n-dims auto-jackstraw will refuse");
    }
    if let Some(s) = pc_sel {
        if let Some(e) = s.elbow {
            ad.uns().add("pca_n_pcs_elbow", e as u32)?;
        }
        if let Some(m) = s.asymptote {
            ad.uns().add("pca_n_pcs_asymptote", m as u32)?;
        }
        if let Some(j) = s.jackstraw {
            ad.uns().add("pca_n_pcs_jackstraw", j as u32)?;
        }
    }
    v.lap("write store");
    if a.write_removed {
        let removed: Vec<usize> = (0..n_cells_in).filter(|&c| !pass_cell[c]).collect();
        let path = a.output.with_extension("removed.zarr");
        write_removed(&path, &counts, &removed, &keep_gene, &gene_new, g, &m.barcodes, &gene_names_kept, &gene_ids_kept, &total, &n_genes, &pct_mt)?;
        eprintln!("cellRNA: {} cells failed QC, written to {}", removed.len(), path.display());
    }
    dec.write(&a.output)?;
    Ok(())
}

fn pca_stats_path(output: &std::path::Path) -> PathBuf {
    PathBuf::from(format!("{}.pca_stats.tsv", output.display()))
}

struct PcSelection {
    elbow: Option<usize>,
    asymptote: Option<usize>,
    jackstraw: Option<usize>,
}

/// Elbow and/or JackStraw on the scaled HVG matrix; prints a summary and writes
/// `<output>.pca_stats.tsv` (pc, variance_ratio, cum_variance_ratio, is_elbow, jackstraw_p,
/// jackstraw_stat, selected_jackstraw; `NA` for a method that was not run).
fn select_pcs(a: &Args, dense: &Mat<f32>, var_ratio: &[f64]) -> Result<PcSelection> {
    use celltools_graph::npcs;
    let k = var_ratio.len();
    let want_e = a.select_pcs == "elbow" || a.select_pcs == "both";
    let want_j = a.select_pcs == "jackstraw" || a.select_pcs == "both";
    let elbow = want_e.then(|| npcs::elbow(var_ratio));
    let asym = (a.select_pcs == "asymptote").then(|| npcs::with_floor(npcs::asymptote(var_ratio, 0.1), k));
    let t0 = std::time::Instant::now();
    let js = if want_j {
        Some(npcs::jackstraw(dense, k, a.jackstraw_replicates, a.jackstraw_prop, a.seed)?)
    } else {
        None
    };
    let js_secs = t0.elapsed().as_secs_f64();
    let n_js = js.as_ref().map(|j| npcs::selected_prefix(&j.p, a.jackstraw_alpha));
    let path = pca_stats_path(&a.output);
    npcs::write_stats_tsv(&path, var_ratio, elbow, js.as_ref(), n_js)?;
    if let Some(m) = asym {
        eprintln!("cellRNA: --select-pcs asymptote: {m} of {k} PCs (first PC within 0.1 of the scree plateau, min 3)");
    }
    if let Some(e) = elbow {
        eprintln!("cellRNA: elbow: {e} of {k} PCs (max distance to the chord of the singular-value curve)");
    }
    if let Some(n) = n_js {
        eprintln!(
            "cellRNA: JackStraw: {n} of {k} PCs with KS p < {} ({} replicates, {:.0}% of HVGs permuted, {js_secs:.1} s)",
            a.jackstraw_alpha,
            a.jackstraw_replicates,
            a.jackstraw_prop * 100.0
        );
        if n == 0 {
            eprintln!("cellRNA: JackStraw: PC1 is not significant; downstream --n-dims auto-jackstraw will refuse");
        }
    }
    eprintln!("cellRNA: PC selection table: {}", path.display());
    Ok(PcSelection { elbow, asymptote: asym, jackstraw: n_js })
}

fn kept_barcodes(all: &[String], kept: &[usize]) -> Vec<String> {
    kept.iter().map(|&c| all[c].clone()).collect()
}

/// Raw-count store for the cells that failed the QC gate, over the same genes as the kept store.
#[allow(clippy::too_many_arguments)]
fn write_removed(
    path: &std::path::Path,
    counts: &CsrMatrix<u32>,
    removed: &[usize],
    keep_gene: &[bool],
    gene_new: &[usize],
    n_vars: usize,
    barcodes: &[String],
    gene_names: &[String],
    gene_ids: &[String],
    total: &[f64],
    n_genes: &[usize],
    pct_mt: &[f64],
) -> Result<()> {
    let n = removed.len();
    let mut offsets = vec![0usize; n + 1];
    let mut cols = Vec::new();
    let mut vals = Vec::new();
    for (i, &c) in removed.iter().enumerate() {
        let row = counts.row(c);
        let mut r: Vec<(usize, u32)> = row
            .col_indices()
            .iter()
            .zip(row.values())
            .filter(|(&gi, _)| keep_gene[gi])
            .map(|(&gi, &v)| (gene_new[gi], v))
            .collect();
        r.sort_by_key(|x| x.0);
        for (j, v) in r {
            cols.push(j);
            vals.push(v);
        }
        offsets[i + 1] = cols.len();
    }
    let raw = CsrMatrix::try_from_csr_data(n, n_vars, offsets, cols, vals).map_err(|e| anyhow::anyhow!("{e:?}"))?;
    celltools_graph::store::prepare_output(path)?;
    let ad: AnnData<Zarr> = AnnData::new(path).context("create removed zarr")?;
    ad.set_x(ArrayData::from(DynCsrMatrix::from(raw.clone())))?;
    ad.layers().add("counts", ArrayData::from(DynCsrMatrix::from(raw)))?;
    ad.set_obs_names(DataFrameIndex::from(kept_barcodes(barcodes, removed)))?;
    ad.set_var_names(DataFrameIndex::from(gene_names.to_vec()))?;
    let obs_cols: Vec<polars::prelude::Column> = vec![
        Series::new("total_counts".into(), removed.iter().map(|&c| total[c]).collect::<Vec<_>>()).into(),
        Series::new("n_genes_by_counts".into(), removed.iter().map(|&c| n_genes[c] as u64).collect::<Vec<_>>()).into(),
        Series::new("pct_counts_mt".into(), removed.iter().map(|&c| pct_mt[c]).collect::<Vec<_>>()).into(),
        Series::new("pass_qc".into(), vec![false; n]).into(),
    ];
    ad.set_obs(DataFrame::new(n, obs_cols)?)?;
    ad.set_var(DataFrame::new(n_vars, vec![Series::new("gene_ids".into(), gene_ids.to_vec()).into()])?)?;
    ad.close()?;
    celltools_graph::store::drop_consolidated(path)?;
    Ok(())
}

/// `pct_counts_mt` and `pass_qc` per h5 barcode (in h5 order) from the cellQC-rna table. Errors when a
/// barcode of the h5 is missing from the table or a column is absent or unparsable.
fn read_qc_table(path: &std::path::Path, barcodes: &[String]) -> Result<(Vec<f64>, Vec<bool>)> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read --qc {}", path.display()))?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = |name: &str| header.iter().position(|h| *h == name).with_context(|| format!("--qc {}: no '{name}' column", path.display()));
    let (c_bc, c_mt, c_pass) = (col("barcode")?, col("pct_counts_mt")?, col("pass_qc")?);
    let mut rows: HashMap<&str, (f64, bool)> = HashMap::new();
    for (i, line) in lines.enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() <= c_bc.max(c_mt).max(c_pass) {
            bail!("--qc {}: line {} has {} fields", path.display(), i + 2, f.len());
        }
        let mt: f64 = f[c_mt].parse().with_context(|| format!("--qc {}: line {}: bad pct_counts_mt '{}'", path.display(), i + 2, f[c_mt]))?;
        let pass = match f[c_pass] {
            "true" | "True" | "1" => true,
            "false" | "False" | "0" => false,
            other => bail!("--qc {}: line {}: pass_qc must be true or false, got '{other}'", path.display(), i + 2),
        };
        rows.insert(f[c_bc], (mt, pass));
    }
    let mut pct_mt = Vec::with_capacity(barcodes.len());
    let mut pass = Vec::with_capacity(barcodes.len());
    for b in barcodes {
        let (m, p) = rows.get(b.as_str()).with_context(|| format!("--qc {}: barcode {b} of the h5 is not in the table (made from another h5?)", path.display()))?;
        pct_mt.push(*m);
        pass.push(*p);
    }
    Ok((pct_mt, pass))
}


#[cfg(test)]
mod test_util;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_util::{tmpdir, write_text};

    fn bcs(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn kept_barcodes_picks_rows_in_the_given_order() {
        assert_eq!(kept_barcodes(&bcs(&["a", "b", "c", "d"]), &[3, 0, 2]), bcs(&["d", "a", "c"]));
        assert!(kept_barcodes(&bcs(&["a"]), &[]).is_empty());
    }

    #[test]
    fn pca_stats_path_appends_suffix_to_the_full_output_name() {
        assert_eq!(pca_stats_path(std::path::Path::new("out/x.zarr")), PathBuf::from("out/x.zarr.pca_stats.tsv"));
    }

    #[test]
    fn read_qc_table_returns_values_in_h5_barcode_order() {
        let d = tmpdir("rna_qc_ok");
        let p = d.join("qc.tsv");
        write_text(&p, "barcode\textra\tpct_counts_mt\tpass_qc\nB\tx\t3.5\tfalse\nA\tx\t1.0\tTrue\nC\tx\t0\t1\nunused\tx\t9\t0\n");
        let (mt, pass) = read_qc_table(&p, &bcs(&["A", "B", "C"])).unwrap();
        assert_eq!(mt, vec![1.0, 3.5, 0.0]);
        assert_eq!(pass, vec![true, false, true]);
    }

    #[test]
    fn read_qc_table_errors_name_the_problem() {
        let d = tmpdir("rna_qc_bad");
        let err = |body: &str, barcodes: &[&str]| {
            let p = d.join("qc.tsv");
            write_text(&p, body);
            format!("{:#}", read_qc_table(&p, &bcs(barcodes)).unwrap_err())
        };
        assert!(err("barcode\tpass_qc\nA\ttrue\n", &["A"]).contains("no 'pct_counts_mt' column"));
        assert!(err("barcode\tpct_counts_mt\tpass_qc\nA\t1\tmaybe\n", &["A"]).contains("pass_qc must be true or false, got 'maybe'"));
        assert!(err("barcode\tpct_counts_mt\tpass_qc\nA\tabc\ttrue\n", &["A"]).contains("line 2: bad pct_counts_mt 'abc'"));
        assert!(err("barcode\tpct_counts_mt\tpass_qc\nA\t1\n", &["A"]).contains("line 2 has 2 fields"));
        assert!(err("barcode\tpct_counts_mt\tpass_qc\nA\t1\ttrue\n", &["A", "B"]).contains("barcode B of the h5 is not in the table"));
    }

    #[test]
    fn select_pcs_runs_only_the_requested_method_and_writes_the_stats_table() {
        let d = tmpdir("rna_select");
        let var_ratio = [0.40, 0.20, 0.10, 0.05, 0.04, 0.03, 0.02, 0.02, 0.02, 0.02];
        let dense = Mat::<f32>::zeros(1, 1); // only jackstraw reads it
        for (mode, elbow, asym) in [("none", false, false), ("elbow", true, false), ("asymptote", false, true)] {
            let out = d.join(format!("{mode}.zarr"));
            let a = Args::parse_from(["cellRNA", "-i", "in", "-o", out.to_str().unwrap(), "--select-pcs", mode]);
            let sel = select_pcs(&a, &dense, &var_ratio).unwrap();
            assert_eq!(sel.elbow.is_some(), elbow, "{mode}");
            assert_eq!(sel.asymptote.is_some(), asym, "{mode}");
            assert!(sel.jackstraw.is_none(), "{mode}");
            if let Some(e) = sel.elbow {
                assert!((1..=var_ratio.len()).contains(&e));
            }
            let t = std::fs::read_to_string(pca_stats_path(&out)).unwrap();
            assert_eq!(t.lines().count(), var_ratio.len() + 1, "{mode}: header + one row per PC");
        }
    }

    #[test]
    fn select_pcs_rejects_an_unknown_method_at_parse_time() {
        let r = Args::try_parse_from(["cellRNA", "-i", "in", "-o", "out", "--select-pcs", "bogus"]);
        assert!(r.is_err());
    }
}
