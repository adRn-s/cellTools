//! scRNA-rs: RNA QC → normalize → HVG (default seurat_v3-style, see `hvg.rs`) → scale → PCA, written to an AnnData zarr.

use anndata::data::{DataFrameIndex, DynCsrMatrix};
use anndata::{AnnData, AnnDataOp, ArrayData, AxisArraysOp, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use clap::Parser;
use faer::Mat;
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{DataFrame, NamedFrom, Series};
use celltools_graph::h5::read_10x_h5;
use celltools_graph::hvg;
use celltools_graph::metrics::mad_lower_bound;
use celltools_graph::rna_core::{pca, scale_columns};
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "scRNA", about = "RNA QC, normalization, HVG and PCA on a 10x h5")]
struct Args {
    #[arg(short, long, help = "10x filtered_feature_bc_matrix.h5")]
    input: PathBuf,
    #[arg(short, long, help = "output AnnData zarr")]
    output: PathBuf,
    /// RNA cell filter: n_genes >= this. "auto" derives it from the data
    /// (MAD lower bound on log1p n_genes, k=3).
    #[arg(long, default_value = "200")]
    min_genes: String,
    /// RNA cell filter: pct_mt < this. Numeric only (no `auto`: pct_mt is near zero in nuclei).
    #[arg(long, default_value_t = 20.0)]
    max_pct_mt: f64,
    #[arg(long, default_value = "MT-")]
    mt_prefix: String,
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
    /// scNeighbors/scEval/scWNN pick it up with `--n-dims auto-elbow|auto-jackstraw`.
    /// The elbow is the maximum distance to the chord of the singular-value curve over the
    /// `--n-pcs` fitted PCs (so it depends on that window); JackStraw keeps the leading PCs with
    /// KS p < `--jackstraw-alpha`.
    #[arg(long, default_value = "none", value_parser = ["none", "elbow", "asymptote", "jackstraw", "both"])]
    select_pcs: String,
    /// JackStraw: number of permutation replicates.
    #[arg(long, default_value_t = 100)]
    jackstraw_replicates: usize,
    /// JackStraw: fraction of the HVGs permuted in each replicate.
    #[arg(long, default_value_t = 0.01)]
    jackstraw_prop: f64,
    /// JackStraw: per-PC significance cut-off.
    #[arg(long, default_value_t = 0.05)]
    jackstraw_alpha: f64,
    #[arg(long, default_value_t = 0)]
    seed: u64,
    #[arg(short = 'p', long, default_value_t = 4)]
    threads: usize,
    /// Also write `<output stem>.removed.zarr` with the cells that fail the QC gate: raw counts
    /// (in `X` and `layers/counts`), the kept-gene `var`, and `obs` QC metrics with `pass_qc` = false.
    /// No normalization, HVG or PCA (fitted on the kept cells only).
    #[arg(long)]
    write_removed: bool,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("scRNA: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    let hvg_spec = a.hvg.resolve()?;
    faer::set_global_parallelism(faer::Par::rayon(a.threads));
    let m = read_10x_h5(&a.input)?;

    // 1. Gene Expression only.
    let keep_gex: Vec<bool> = m.feature_types.iter().map(|t| t == "Gene Expression").collect();
    let counts = filter_genes_by_mask(&m.counts, &keep_gex);
    let gene_ids: Vec<String> = m.gene_ids.iter().zip(&keep_gex).filter(|(_, k)| **k).map(|(g, _)| g.clone()).collect();
    let gene_names: Vec<String> = m.gene_names.iter().zip(&keep_gex).filter(|(_, k)| **k).map(|(g, _)| g.clone()).collect();
    let is_mt: Vec<bool> = gene_names.iter().map(|g| g.starts_with(&a.mt_prefix)).collect();
    if !is_mt.iter().any(|&m| m) {
        eprintln!("scRNA: warning: --mt-prefix '{}' matches no genes (match is case-sensitive; mouse uses 'mt-')", a.mt_prefix);
    }
    let n_cells_in = counts.nrows();

    // 2. Per-cell metrics, then cell filters, then gene filter (scanpy order).
    let mut total = vec![0f64; n_cells_in];
    let mut n_genes = vec![0usize; n_cells_in];
    let mut mt_sum = vec![0f64; n_cells_in];
    for (c, row) in counts.row_iter().enumerate() {
        for (&g, &v) in row.col_indices().iter().zip(row.values()) {
            total[c] += v as f64;
            n_genes[c] += 1;
            if is_mt[g] {
                mt_sum[c] += v as f64;
            }
        }
    }
    let pct_mt: Vec<f64> = (0..n_cells_in)
        .map(|c| if total[c] > 0.0 { 100.0 * mt_sum[c] / total[c] } else { 0.0 })
        .collect();

    let log_ng: Vec<f64> = n_genes.iter().map(|&g| (g as f64).ln_1p()).collect();
    // Gate on log1p n_genes: "auto" is the MAD lower bound (no round-trip, no clamp needed).
    let log_min_genes = if a.min_genes == "auto" {
        let t = mad_lower_bound(&log_ng, 3.0);
        eprintln!("scRNA: auto min_genes = {:.1} (MAD lower bound on log1p n_genes)", t.exp_m1().max(0.0));
        t
    } else {
        a.min_genes.parse::<f64>().with_context(|| format!("invalid --min-genes '{}' (number or 'auto')", a.min_genes))?.max(0.0).ln_1p()
    };
    let pass_cell: Vec<bool> = (0..n_cells_in)
        .map(|c| log_ng[c] >= log_min_genes && pct_mt[c] < a.max_pct_mt)
        .collect();

    // Per-barcode QC table covers every input barcode.
    write_qc_tsv(&a.output, &m.barcodes, &total, &n_genes, &pct_mt, &pass_cell)?;

    let kept_cells: Vec<usize> = (0..n_cells_in).filter(|&c| pass_cell[c]).collect();
    if kept_cells.is_empty() {
        eprintln!("scRNA: no cells pass QC (min_genes={:.1}, max_pct_mt={})", log_min_genes.exp_m1(), a.max_pct_mt);
        std::process::exit(2);
    }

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
        eprintln!("scRNA: cutoff mode selected {k} HVGs (PCA cost grows with the square of this; cap it with --hvg-max-genes)");
    }
    let hvg_idx: Vec<usize> = (0..g).filter(|&j| hvg_rank[j].is_some()).collect();
    let n_hvg = hvg_idx.len();
    if n_hvg < 2 || a.n_pcs >= n.min(n_hvg) {
        bail!("n_pcs ({}) must be < min(n_cells, n_hvg) = {}", a.n_pcs, n.min(n_hvg));
    }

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

    // 6. PCA via thin SVD, svd_flip sign convention (largest-|value| entry positive per component).
    let (scores, var_ratio) = pca(&dense, a.n_pcs);

    // 6b. Optional choice of the number of PCs (npcs.rs). Off by default: nothing below changes.
    let pc_sel = if a.select_pcs == "none" {
        None
    } else {
        Some(select_pcs(&a, &dense, &var_ratio)?)
    };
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
    if a.write_removed {
        let removed: Vec<usize> = (0..n_cells_in).filter(|&c| !pass_cell[c]).collect();
        let path = a.output.with_extension("removed.zarr");
        write_removed(&path, &counts, &removed, &keep_gene, &gene_new, g, &m.barcodes, &gene_names_kept, &gene_ids_kept, &total, &n_genes, &pct_mt)?;
        eprintln!("scRNA: {} cells failed QC, written to {}", removed.len(), path.display());
    }
    Ok(())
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
    let path = PathBuf::from(format!("{}.pca_stats.tsv", a.output.display()));
    npcs::write_stats_tsv(&path, var_ratio, elbow, js.as_ref(), n_js)?;
    if let Some(m) = asym {
        eprintln!("scRNA: --select-pcs asymptote: {m} of {k} PCs (first PC within 0.1 of the scree plateau, min 3)");
    }
    if let Some(e) = elbow {
        eprintln!("scRNA: elbow: {e} of {k} PCs (max distance to the chord of the singular-value curve)");
    }
    if let Some(n) = n_js {
        eprintln!(
            "scRNA: JackStraw: {n} of {k} PCs with KS p < {} ({} replicates, {:.0}% of HVGs permuted, {js_secs:.1} s)",
            a.jackstraw_alpha,
            a.jackstraw_replicates,
            a.jackstraw_prop * 100.0
        );
        if n == 0 {
            eprintln!("scRNA: JackStraw: PC1 is not significant; downstream --n-dims auto-jackstraw will refuse");
        }
    }
    eprintln!("scRNA: PC selection table: {}", path.display());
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

fn write_qc_tsv(out: &PathBuf, barcodes: &[String], total: &[f64], n_genes: &[usize], pct_mt: &[f64], pass: &[bool]) -> Result<()> {
    let path = out.with_extension("qc.tsv");
    let mut f = std::io::BufWriter::new(std::fs::File::create(&path).with_context(|| path.display().to_string())?);
    writeln!(f, "barcode\ttotal_counts\tn_genes_by_counts\tpct_counts_mt\tpass_qc")?;
    for i in 0..barcodes.len() {
        writeln!(f, "{}\t{}\t{}\t{}\t{}", barcodes[i], total[i], n_genes[i], pct_mt[i], pass[i])?;
    }
    Ok(())
}

fn filter_genes_by_mask(m: &CsrMatrix<u32>, keep: &[bool]) -> CsrMatrix<u32> {
    let new_idx: Vec<usize> = {
        let mut acc = 0usize;
        keep.iter().map(|&k| { let v = acc; if k { acc += 1; } v }).collect()
    };
    let n_keep = keep.iter().filter(|&&k| k).count();
    let mut offsets = vec![0usize; m.nrows() + 1];
    let mut cols = Vec::new();
    let mut vals = Vec::new();
    for (r, row) in m.row_iter().enumerate() {
        for (&g, &v) in row.col_indices().iter().zip(row.values()) {
            if keep[g] {
                cols.push(new_idx[g]);
                vals.push(v);
            }
        }
        offsets[r + 1] = cols.len();
    }
    CsrMatrix::try_from_csr_data(m.nrows(), n_keep, offsets, cols, vals).expect("valid CSR")
}

