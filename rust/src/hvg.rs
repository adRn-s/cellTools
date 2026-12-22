//! Highly-variable-gene (HVG) selection, shared by cellRNA-rs (and reusable by cellDoublet-rs).
//!
//! Three algorithms, named after what they compute (package names are presets, see [`Preset`]):
//!
//! * `loess_variance`: variance of clipped, loess-standardized raw counts (mean-variance trend
//!   fitted by loess on the log10 scale). Seurat `vst` / scanpy `seurat_v3` / scvi-tools.
//! * `binned_dispersion`: dispersion (variance / mean) of the expm1 of the log-normalized data,
//!   normalized within bins of the gene mean. Seurat `mean.var.plot` / `dispersion` and scanpy
//!   `flavor='seurat'` and `'cell_ranger'` are parameter choices of this one algorithm
//!   (bin edges, within-bin normalization, log or linear scale).
//! * `pearson_residuals`: variance of analytic Pearson residuals of the counts under a
//!   depth x gene negative-binomial null (scanpy `flavor='pearson_residuals'`).
//!
//! Everything works on sparse rows `Vec<(gene, count)>` (cells x genes, counts after the gene filter).

use anyhow::{bail, Result};
use clap::ValueEnum;
use rayon::prelude::*;

pub type Rows = [Vec<(usize, f32)>];

// ---------------------------------------------------------------------------------------------
// Configuration

/// Named bundle of method + parameters mimicking another framework. Explicit `--hvg-*` flags
/// override the bundle.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Preset {
    /// loess_variance, span 0.3 (Seurat `vst`, scanpy `seurat_v3`, scvi-tools / MultiVI). The default.
    #[value(name = "seurat_v3")]
    SeuratV3,
    /// binned_dispersion, 20 equal-width bins, z-score, log scale (scanpy `seurat`, Seurat `disp`).
    #[value(name = "seurat")]
    Seurat,
    /// binned_dispersion, 20 percentile bins, median/MAD, linear scale (scanpy `cell_ranger`).
    #[value(name = "cell_ranger")]
    CellRanger,
    /// pearson_residuals, theta 100 (scanpy `pearson_residuals`).
    #[value(name = "pearson_residuals")]
    PearsonResiduals,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Method {
    #[value(name = "loess_variance")]
    LoessVariance,
    #[value(name = "binned_dispersion")]
    BinnedDispersion,
    #[value(name = "pearson_residuals")]
    PearsonResiduals,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Binning {
    /// equal-width bins over the range of the gene means
    #[value(name = "width")]
    Width,
    /// bins at percentiles of the gene means
    #[value(name = "quantile")]
    Quantile,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum DispNorm {
    /// (d - mean) / sd within each bin
    #[value(name = "zscore")]
    ZScore,
    /// (d - median) / MAD within each bin (MAD scaled by 1/0.6745)
    #[value(name = "mad")]
    Mad,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Scale {
    /// log(dispersion) and log1p(mean)
    #[value(name = "log")]
    Log,
    /// dispersion and mean as they are
    #[value(name = "linear")]
    Linear,
}

impl Binning {
    pub fn name(self) -> &'static str {
        match self { Binning::Width => "width", Binning::Quantile => "quantile" }
    }
}
impl DispNorm {
    pub fn name(self) -> &'static str {
        match self { DispNorm::ZScore => "zscore", DispNorm::Mad => "mad" }
    }
}
impl Scale {
    pub fn name(self) -> &'static str {
        match self { Scale::Log => "log", Scale::Linear => "linear" }
    }
}

pub const DEFAULT_SPAN: f64 = 0.3;
pub const DEFAULT_N_BINS: usize = 20;
pub const DEFAULT_THETA: f64 = 100.0;
pub const DEFAULT_MIN_MEAN: f64 = 0.0125;
pub const DEFAULT_MAX_MEAN: f64 = 3.0;
pub const DEFAULT_MIN_DISP: f64 = 0.5;

/// Command-line surface (flattened into cellRNA-rs). Every field is optional so that explicit
/// flags can be told apart from preset / default values.
#[derive(clap::Args, Debug, Default, Clone)]
pub struct HvgArgs {
    /// HVG preset mimicking another framework: a bundle of --hvg-method and its parameters.
    /// Explicit --hvg-* flags override the bundle. Without any --hvg-* flag the run is
    /// `seurat_v3` (identical to previous releases).
    #[arg(long, value_enum, help_heading = "HVG selection")]
    pub hvg_preset: Option<Preset>,
    /// HVG algorithm. loess_variance: variance of loess-standardized clipped raw counts.
    /// binned_dispersion: dispersion of the log-normalized data, normalized within mean bins.
    /// pearson_residuals: variance of analytic Pearson residuals of the raw counts.
    #[arg(long, value_enum, help_heading = "HVG selection")]
    pub hvg_method: Option<Method>,
    /// loess_variance: loess span of the log10(variance) ~ log10(mean) trend [default: 0.3].
    #[arg(long, help_heading = "HVG selection")]
    pub hvg_span: Option<f64>,
    /// binned_dispersion: number of mean bins [default: 20].
    #[arg(long, help_heading = "HVG selection")]
    pub hvg_n_bins: Option<usize>,
    /// binned_dispersion: bin edges, equal-width over the mean range or at mean percentiles
    /// [default: width].
    #[arg(long, value_enum, help_heading = "HVG selection")]
    pub hvg_binning: Option<Binning>,
    /// binned_dispersion: within-bin normalization of the dispersion [default: zscore].
    #[arg(long, value_enum, help_heading = "HVG selection")]
    pub hvg_disp_norm: Option<DispNorm>,
    /// binned_dispersion: log(dispersion) and log1p(mean), or both linear [default: log].
    #[arg(long, value_enum, help_heading = "HVG selection")]
    pub hvg_scale: Option<Scale>,
    /// binned_dispersion cutoff mode: keep genes with mean > this (on --hvg-scale; default 0.0125).
    /// Any of the three cutoffs switches from "top --n-hvg" to cutoff selection (--n-hvg is then
    /// ignored; unset cutoffs take their default).
    #[arg(long, help_heading = "HVG selection")]
    pub hvg_min_mean: Option<f64>,
    /// binned_dispersion cutoff mode: keep genes with mean < this (default 3).
    #[arg(long, help_heading = "HVG selection")]
    pub hvg_max_mean: Option<f64>,
    /// binned_dispersion cutoff mode: keep genes with normalized dispersion > this (default 0.5).
    #[arg(long, help_heading = "HVG selection")]
    pub hvg_min_disp: Option<f64>,
    /// binned_dispersion cutoff mode: keep at most this many genes (best normalized dispersion
    /// first). The cutoffs alone can select thousands of genes, and PCA time grows with the square
    /// of that number.
    #[arg(long, help_heading = "HVG selection")]
    pub hvg_max_genes: Option<usize>,
    /// pearson_residuals: negative-binomial overdispersion theta (inf = Poisson) [default: 100].
    #[arg(long, help_heading = "HVG selection")]
    pub hvg_theta: Option<f64>,
    /// Per-batch HVG selection: TSV `barcode<TAB>batch` (optional header line starting with
    /// `barcode`; every kept cell needs a label). Each batch is scored on its own, then genes are
    /// ordered by the number of batches that select them and by median per-batch rank (scanpy's
    /// batch_key rule for seurat_v3), and the top --n-hvg are kept. Not combinable with cutoff
    /// mode. The labels are written to obs/hvg_batch.
    #[arg(long, help_heading = "HVG selection")]
    pub hvg_batch_file: Option<std::path::PathBuf>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct DispersionParams {
    pub n_bins: usize,
    pub binning: Binning,
    pub norm: DispNorm,
    pub scale: Scale,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Cutoffs {
    pub min_mean: f64,
    pub max_mean: f64,
    pub min_disp: f64,
    /// keep at most this many genes (best normalized dispersion first)
    pub max_genes: Option<usize>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Spec {
    LoessVariance { span: f64 },
    BinnedDispersion { p: DispersionParams, cutoffs: Option<Cutoffs> },
    PearsonResiduals { theta: f64 },
}

/// Resolved configuration. `explicit` is true when any --hvg-* flag was given.
#[derive(Clone, Debug, PartialEq)]
pub struct Resolved {
    pub spec: Spec,
    pub explicit: bool,
    pub batch_file: Option<std::path::PathBuf>,
}

impl Spec {
    pub fn method_name(&self) -> &'static str {
        match self {
            Spec::LoessVariance { .. } => "loess_variance",
            Spec::BinnedDispersion { .. } => "binned_dispersion",
            Spec::PearsonResiduals { .. } => "pearson_residuals",
        }
    }
}

impl HvgArgs {
    /// Preset defaults, then --hvg-method, then explicit parameters. Parameters that the
    /// resolved method does not use are an error, not silently ignored.
    pub fn resolve(&self) -> Result<Resolved> {
        let preset_method = self.hvg_preset.map(|p| match p {
            Preset::SeuratV3 => Method::LoessVariance,
            Preset::Seurat | Preset::CellRanger => Method::BinnedDispersion,
            Preset::PearsonResiduals => Method::PearsonResiduals,
        });
        if let (Some(pm), Some(m)) = (preset_method, self.hvg_method) {
            if pm != m {
                bail!(
                    "--hvg-preset {:?} is a {:?} preset and conflicts with --hvg-method {:?}",
                    self.hvg_preset.unwrap(), pm, m
                );
            }
        }
        let method = self.hvg_method.or(preset_method).unwrap_or(Method::LoessVariance);

        let used_loess = self.hvg_span.is_some();
        let used_disp = self.hvg_n_bins.is_some() || self.hvg_binning.is_some() || self.hvg_disp_norm.is_some() || self.hvg_scale.is_some();
        let cutoff_given = self.hvg_min_mean.is_some() || self.hvg_max_mean.is_some() || self.hvg_min_disp.is_some();
        let used_cut = cutoff_given || self.hvg_max_genes.is_some();
        let used_pearson = self.hvg_theta.is_some();
        let wrong = |flag: &str, m: &str| -> Result<()> { bail!("{flag} does not apply to --hvg-method {m}") };
        match method {
            Method::LoessVariance => {
                if used_disp { wrong("--hvg-n-bins/--hvg-binning/--hvg-disp-norm/--hvg-scale", "loess_variance")?; }
                if used_cut { wrong("--hvg-min-mean/--hvg-max-mean/--hvg-min-disp", "loess_variance")?; }
                if used_pearson { wrong("--hvg-theta", "loess_variance")?; }
            }
            Method::BinnedDispersion => {
                if used_loess { wrong("--hvg-span", "binned_dispersion")?; }
                if used_pearson { wrong("--hvg-theta", "binned_dispersion")?; }
            }
            Method::PearsonResiduals => {
                if used_loess { wrong("--hvg-span", "pearson_residuals")?; }
                if used_disp { wrong("--hvg-n-bins/--hvg-binning/--hvg-disp-norm/--hvg-scale", "pearson_residuals")?; }
                if used_cut { wrong("--hvg-min-mean/--hvg-max-mean/--hvg-min-disp", "pearson_residuals")?; }
            }
        }

        let spec = match method {
            Method::LoessVariance => {
                let span = self.hvg_span.unwrap_or(DEFAULT_SPAN);
                if !(span > 0.0 && span <= 1.0) {
                    bail!("--hvg-span must be in (0, 1], got {span}");
                }
                Spec::LoessVariance { span }
            }
            Method::BinnedDispersion => {
                let (b, n, s) = match self.hvg_preset {
                    Some(Preset::CellRanger) => (Binning::Quantile, DispNorm::Mad, Scale::Linear),
                    _ => (Binning::Width, DispNorm::ZScore, Scale::Log),
                };
                let p = DispersionParams {
                    n_bins: self.hvg_n_bins.unwrap_or(DEFAULT_N_BINS),
                    binning: self.hvg_binning.unwrap_or(b),
                    norm: self.hvg_disp_norm.unwrap_or(n),
                    scale: self.hvg_scale.unwrap_or(s),
                };
                if p.n_bins < 1 {
                    bail!("--hvg-n-bins must be >= 1");
                }
                if self.hvg_max_genes.is_some() && !cutoff_given {
                    bail!("--hvg-max-genes caps the cutoff mode: give at least one of --hvg-min-mean/--hvg-max-mean/--hvg-min-disp");
                }
                if self.hvg_max_genes == Some(0) {
                    bail!("--hvg-max-genes must be >= 1");
                }
                let cutoffs = used_cut.then(|| Cutoffs {
                    min_mean: self.hvg_min_mean.unwrap_or(DEFAULT_MIN_MEAN),
                    max_mean: self.hvg_max_mean.unwrap_or(DEFAULT_MAX_MEAN),
                    min_disp: self.hvg_min_disp.unwrap_or(DEFAULT_MIN_DISP),
                    max_genes: self.hvg_max_genes,
                });
                Spec::BinnedDispersion { p, cutoffs }
            }
            Method::PearsonResiduals => {
                let theta = self.hvg_theta.unwrap_or(DEFAULT_THETA);
                if !(theta > 0.0) {
                    bail!("--hvg-theta must be > 0, got {theta}");
                }
                Spec::PearsonResiduals { theta }
            }
        };
        let explicit = self.hvg_preset.is_some() || self.hvg_method.is_some() || used_loess || used_disp || used_cut || used_pearson || self.hvg_batch_file.is_some();
        if self.hvg_batch_file.is_some() && matches!(spec, Spec::BinnedDispersion { cutoffs: Some(_), .. }) {
            bail!("--hvg-batch-file cannot be combined with the --hvg-min-mean/--hvg-max-mean/--hvg-min-disp cutoff mode");
        }
        Ok(Resolved { spec, explicit, batch_file: self.hvg_batch_file.clone() })
    }
}

// ---------------------------------------------------------------------------------------------
// Selection driver

/// Result of one HVG selection over `g` genes.
pub struct Selection {
    /// `Some(rank)` (0 = best) for selected genes.
    pub rank: Vec<Option<usize>>,
    /// loess_variance only: the normalized variance (`var/variances_norm`).
    pub variances_norm: Option<Vec<f64>>,
    /// Further per-gene columns of the method (name, values), written to `var`.
    pub columns: Vec<(&'static str, Vec<f64>)>,
    /// The per-gene value the ranking is based on (higher = more variable; NaN never ranks).
    pub score: Vec<f64>,
    /// Number of batches that selected each gene (batched selection only).
    pub n_batches_selected: Option<Vec<usize>>,
}

/// Run the resolved method. `totals` are per-cell total counts and `target_sum` the library size
/// used for log-normalization (only binned_dispersion needs them). `n_top` is ignored in cutoff mode.
pub fn select(
    spec: &Spec,
    rows: &Rows,
    totals: &[f64],
    target_sum: f64,
    g: usize,
    n_top: usize,
    threads: usize,
) -> Result<Selection> {
    let n = rows.len();
    match spec {
        Spec::LoessVariance { span } => {
            let stats = gene_stats(rows, g);
            let nv = loess_variance(rows, &stats, n, *span);
            Ok(Selection { rank: rank_top(&nv, n_top), score: nv.clone(), variances_norm: Some(nv), columns: vec![], n_batches_selected: None })
        }
        Spec::BinnedDispersion { p, cutoffs } => {
            let stats = normalized_mean_var(rows, totals, target_sum, g, p.scale == Scale::Linear);
            let d = binned_dispersion(&stats, p);
            let rank = match cutoffs {
                Some(c) => select_by_cutoffs(&d, c),
                None => rank_top(&d.dispersion_norm, n_top),
            };
            Ok(Selection {
                rank,
                score: d.dispersion_norm.clone(),
                variances_norm: None,
                columns: vec![("dispersions", d.dispersion), ("dispersions_norm", d.dispersion_norm)],
                n_batches_selected: None,
            })
        }
        Spec::PearsonResiduals { theta } => {
            let rv = pearson_residual_variance(rows, g, *theta, threads)?;
            Ok(Selection { rank: rank_top(&rv, n_top), score: rv.clone(), variances_norm: None, columns: vec![("residual_variances", rv)], n_batches_selected: None })
        }
    }
}

/// Read `barcode<TAB>batch` labels and return (batch index per entry of `barcodes`, batch names
/// in order of first appearance among `barcodes`).
pub fn read_batch_file(path: &std::path::Path, barcodes: &[String]) -> Result<(Vec<usize>, Vec<String>)> {
    use std::collections::HashMap;
    let txt = std::fs::read_to_string(path).map_err(|e| anyhow::anyhow!("{}: {e}", path.display()))?;
    let mut label: HashMap<&str, &str> = HashMap::new();
    for (ln, line) in txt.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let mut f = line.split('\t');
        let (bc, b) = match (f.next(), f.next()) {
            (Some(bc), Some(b)) => (bc.trim(), b.trim()),
            _ => bail!("{}:{}: expected barcode<TAB>batch", path.display(), ln + 1),
        };
        if ln == 0 && bc == "barcode" {
            continue;
        }
        if label.insert(bc, b).is_some() {
            bail!("{}:{}: barcode '{bc}' listed twice", path.display(), ln + 1);
        }
    }
    let mut names: Vec<String> = Vec::new();
    let mut idx = Vec::with_capacity(barcodes.len());
    for bc in barcodes {
        let b = label.get(bc.as_str()).ok_or_else(|| anyhow::anyhow!("{}: no batch label for barcode '{bc}'", path.display()))?;
        let k = match names.iter().position(|x| x == b) {
            Some(k) => k,
            None => {
                names.push(b.to_string());
                names.len() - 1
            }
        };
        idx.push(k);
    }
    Ok((idx, names))
}

/// Merge per-batch scores (one vector per batch, higher = more variable) the way scanpy's
/// seurat_v3 `batch_key` does: rank genes within each batch (0 = best, NaN scores unranked),
/// count in how many batches a gene is in the top `n_top`, then order genes by that count
/// (descending) and by the median per-batch rank (ascending); the first `n_top` are selected.
/// Returns (rank, number of batches that selected each gene, median per-batch rank).
pub fn merge_batches(scores: &[Vec<f64>], n_top: usize) -> (Vec<Option<usize>>, Vec<usize>, Vec<f64>) {
    let g = scores[0].len();
    let ranks: Vec<Vec<Option<usize>>> = scores.iter().map(|s| rank_top(s, usize::MAX)).collect();
    let mut nb = vec![0usize; g];
    let mut med = vec![f64::NAN; g];
    for j in 0..g {
        let mut r: Vec<f64> = Vec::new();
        for b in &ranks {
            if let Some(x) = b[j] {
                r.push(x as f64);
                if x < n_top {
                    nb[j] += 1;
                }
            }
        }
        if !r.is_empty() {
            med[j] = median(&mut r);
        }
    }
    let mut order: Vec<usize> = (0..g).filter(|&j| med[j].is_finite()).collect();
    order.sort_by(|&a, &b| nb[b].cmp(&nb[a]).then(med[a].total_cmp(&med[b])).then(a.cmp(&b)));
    let mut rank = vec![None; g];
    for (r, &j) in order.iter().take(n_top).enumerate() {
        rank[j] = Some(r);
    }
    (rank, nb, med)
}

/// Batch-aware [`select`]: every batch (`batch[i]` = batch of cell i, `0..n_batches`) is scored
/// on its own cells, then merged with [`merge_batches`]. `variances_norm` / method columns are the
/// mean over batches (NaN ignored). Cutoff mode is not supported.
pub fn select_batched(
    spec: &Spec,
    rows: &Rows,
    totals: &[f64],
    target_sum: f64,
    g: usize,
    n_top: usize,
    threads: usize,
    batch: &[usize],
    n_batches: usize,
) -> Result<Selection> {
    if matches!(spec, Spec::BinnedDispersion { cutoffs: Some(_), .. }) {
        bail!("batched selection does not support cutoff mode");
    }
    let mut scores = Vec::new();
    let mut sels: Vec<Selection> = Vec::new();
    for b in 0..n_batches {
        let ids: Vec<usize> = (0..rows.len()).filter(|&i| batch[i] == b).collect();
        if ids.len() < 10 {
            bail!("batch {b} has only {} cells (need at least 10 for per-batch HVG selection)", ids.len());
        }
        let sub: Vec<Vec<(usize, f32)>> = ids.iter().map(|&i| rows[i].clone()).collect();
        let tot: Vec<f64> = ids.iter().map(|&i| totals[i]).collect();
        let s = select(spec, &sub, &tot, target_sum, g, n_top, threads)?;
        scores.push(s.score.clone());
        sels.push(s);
    }
    let (rank, nb, _med) = merge_batches(&scores, n_top);
    let mean_cols = |get: &dyn Fn(&Selection) -> &Vec<f64>| -> Vec<f64> {
        (0..g)
            .map(|j| {
                let v: Vec<f64> = sels.iter().map(|s| get(s)[j]).filter(|x| x.is_finite()).collect();
                if v.is_empty() { f64::NAN } else { v.iter().sum::<f64>() / v.len() as f64 }
            })
            .collect()
    };
    let variances_norm = sels[0].variances_norm.as_ref().map(|_| mean_cols(&|s: &Selection| s.variances_norm.as_ref().unwrap()));
    let columns: Vec<(&'static str, Vec<f64>)> = (0..sels[0].columns.len())
        .map(|c| (sels[0].columns[c].0, mean_cols(&|s: &Selection| &s.columns[c].1)))
        .collect();
    let score = mean_cols(&|s: &Selection| &s.score);
    Ok(Selection { rank, variances_norm, columns, score, n_batches_selected: Some(nb) })
}

/// Parameters of the run, for `uns/hvg` (strings and numbers only).
pub fn params_mapping(spec: &Spec, n_hvg: usize, n_batches: Option<usize>) -> anndata::data::Mapping {
    use anndata::Data;
    use std::collections::HashMap;
    let mut m: HashMap<String, Data> = HashMap::new();
    let s = |v: &str| Data::from(v.to_string());
    m.insert("method".into(), s(spec.method_name()));
    match spec {
        Spec::LoessVariance { span } => {
            m.insert("span".into(), Data::from(*span));
        }
        Spec::BinnedDispersion { p, cutoffs } => {
            m.insert("n_bins".into(), Data::from(p.n_bins as u64));
            m.insert("binning".into(), s(p.binning.name()));
            m.insert("disp_norm".into(), s(p.norm.name()));
            m.insert("scale".into(), s(p.scale.name()));
            if let Some(c) = cutoffs {
                m.insert("min_mean".into(), Data::from(c.min_mean));
                m.insert("max_mean".into(), Data::from(c.max_mean));
                m.insert("min_disp".into(), Data::from(c.min_disp));
                if let Some(mg) = c.max_genes {
                    m.insert("max_genes".into(), Data::from(mg as u64));
                }
            }
        }
        Spec::PearsonResiduals { theta } => {
            m.insert("theta".into(), Data::from(*theta));
        }
    }
    let cutoff_mode = matches!(spec, Spec::BinnedDispersion { cutoffs: Some(_), .. });
    m.insert("selection".into(), s(if cutoff_mode { "cutoffs" } else { "top_n" }));
    if !cutoff_mode {
        m.insert("n_top_genes".into(), Data::from(n_hvg as u64));
    }
    if let Some(nb) = n_batches {
        m.insert("n_batches".into(), Data::from(nb as u64));
    }
    anndata::data::Mapping::from(m)
}

/// Rank by value descending; top `n` get Some(rank), non-finite values never rank.
pub fn rank_top(values: &[f64], n: usize) -> Vec<Option<usize>> {
    let mut order: Vec<usize> = (0..values.len()).filter(|&j| values[j].is_finite()).collect();
    order.sort_by(|&a, &b| values[b].total_cmp(&values[a]).then(a.cmp(&b)));
    let mut out = vec![None; values.len()];
    for (rank, &j) in order.iter().take(n).enumerate() {
        out[j] = Some(rank);
    }
    out
}

/// Per-gene (mean, variance with ddof=1) over all kept cells, zeros included.
pub fn gene_stats(rows: &Rows, g: usize) -> Vec<(f64, f64)> {
    let n = rows.len() as f64;
    let mut s1 = vec![0f64; g];
    let mut s2 = vec![0f64; g];
    for r in rows {
        for &(j, v) in r {
            s1[j] += v as f64;
            s2[j] += (v as f64) * (v as f64);
        }
    }
    (0..g)
        .map(|j| {
            let mean = s1[j] / n;
            let var = if n > 1.0 { (s2[j] - n * mean * mean) / (n - 1.0) } else { 0.0 };
            (mean, var.max(0.0))
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// binned_dispersion

/// (mean, variance ddof=1) per gene, zeros included, of `counts / total * target_sum`
/// (= expm1 of the log-normalized data), or of its log1p (the stored X) if `log_input`.
pub fn normalized_mean_var(rows: &Rows, totals: &[f64], target_sum: f64, g: usize, log_input: bool) -> Vec<(f64, f64)> {
    let n = rows.len() as f64;
    let mut s1 = vec![0f64; g];
    let mut s2 = vec![0f64; g];
    for (r, &t) in rows.iter().zip(totals) {
        for &(j, v) in r {
            let x = v as f64 / t * target_sum;
            let x = if log_input { x.ln_1p() } else { x };
            s1[j] += x;
            s2[j] += x * x;
        }
    }
    (0..g)
        .map(|j| {
            let mean = s1[j] / n;
            let var = if n > 1.0 { (s2[j] - n * mean * mean) / (n - 1.0) } else { 0.0 };
            (mean, var.max(0.0))
        })
        .collect()
}

pub struct Dispersion {
    /// gene mean on the algorithm's scale (log1p of the mean for `Scale::Log`)
    pub mean: Vec<f64>,
    pub dispersion: Vec<f64>,
    pub dispersion_norm: Vec<f64>,
}

/// Dispersion normalized within mean bins. `stats` = (mean, variance) of the expm1 data.
/// Matches scanpy `highly_variable_genes` flavor 'seurat' (width, zscore, log) and
/// 'cell_ranger' (quantile, mad, linear).
pub fn binned_dispersion(stats: &[(f64, f64)], p: &DispersionParams) -> Dispersion {
    let g = stats.len();
    let mut mean = vec![0f64; g];
    let mut disp = vec![0f64; g];
    for j in 0..g {
        let m = if stats[j].0 == 0.0 { 1e-12 } else { stats[j].0 };
        let d = stats[j].1 / m;
        match p.scale {
            Scale::Log => {
                disp[j] = if d == 0.0 { f64::NAN } else { d.ln() };
                mean[j] = m.ln_1p();
            }
            Scale::Linear => {
                disp[j] = d;
                mean[j] = m;
            }
        }
    }
    let edges = bin_edges(&mean, p);
    let nb = edges.len() - 1;
    let bin: Vec<usize> = mean
        .iter()
        .map(|&v| edges.partition_point(|&e| e < v).saturating_sub(1).min(nb - 1))
        .collect();
    let mut groups: Vec<Vec<f64>> = vec![Vec::new(); nb];
    for j in 0..g {
        if disp[j].is_finite() {
            groups[bin[j]].push(disp[j]);
        }
    }
    // (center, scale) per bin
    let cs: Vec<(f64, f64)> = groups
        .iter_mut()
        .map(|v| match p.norm {
            DispNorm::ZScore => {
                let k = v.len();
                if k == 0 {
                    return (f64::NAN, f64::NAN);
                }
                let mu = v.iter().sum::<f64>() / k as f64;
                if k == 1 {
                    // single gene in the bin: scanpy sets std = mean, mean = 0
                    return (0.0, mu);
                }
                let sd = (v.iter().map(|x| (x - mu) * (x - mu)).sum::<f64>() / (k - 1) as f64).sqrt();
                (mu, sd)
            }
            DispNorm::Mad => {
                if v.is_empty() {
                    return (f64::NAN, f64::NAN);
                }
                let med = median(v);
                let mut dev: Vec<f64> = v.iter().map(|x| (x - med).abs()).collect();
                let mad = median(&mut dev) / 0.6744897501960817;
                (med, mad + 1e-12)
            }
        })
        .collect();
    let norm: Vec<f64> = (0..g)
        .map(|j| {
            let (c, s) = cs[bin[j]];
            (disp[j] - c) / s
        })
        .collect();
    Dispersion { mean, dispersion: disp, dispersion_norm: norm }
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.total_cmp(b));
    let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
}

/// numpy `percentile` (linear interpolation) of a sorted slice.
fn percentile(sorted: &[f64], q: f64) -> f64 {
    let pos = q / 100.0 * (sorted.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(sorted.len() - 1);
    sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo as f64)
}

/// Right-closed bins (e_k, e_{k+1}].
/// width: pandas `cut(x, bins=n)` (linspace over the range, outer edges widened by 0.1 %).
/// quantile: percentiles k*100/n for k = 2..n (10, 15, ..., 100 for n = 20, as scanpy
/// 'cell_ranger'), with open outer edges.
fn bin_edges(mean: &[f64], p: &DispersionParams) -> Vec<f64> {
    let mut sorted: Vec<f64> = mean.iter().copied().filter(|x| x.is_finite()).collect();
    sorted.sort_by(|a, b| a.total_cmp(b));
    if sorted.is_empty() {
        return vec![f64::NEG_INFINITY, f64::INFINITY];
    }
    match p.binning {
        Binning::Width => {
            let (mn, mx) = (sorted[0], sorted[sorted.len() - 1]);
            if mn == mx {
                return vec![f64::NEG_INFINITY, f64::INFINITY];
            }
            let n = p.n_bins;
            let mut e: Vec<f64> = (0..=n).map(|k| mn + (mx - mn) * k as f64 / n as f64).collect();
            let adj = (mx - mn) * 0.001;
            e[0] -= adj;
            e[n] += adj;
            e
        }
        Binning::Quantile => {
            let n = p.n_bins;
            let mut e = vec![f64::NEG_INFINITY];
            for k in 2..=n {
                e.push(percentile(&sorted, 100.0 * k as f64 / n as f64));
            }
            e.push(f64::INFINITY);
            e
        }
    }
}

/// Genes with mean > min_mean, mean < max_mean and dispersion_norm > min_disp, ranked by
/// dispersion_norm descending.
pub fn select_by_cutoffs(d: &Dispersion, c: &Cutoffs) -> Vec<Option<usize>> {
    let g = d.mean.len();
    let pass: Vec<usize> = (0..g)
        .filter(|&j| d.mean[j] > c.min_mean && d.mean[j] < c.max_mean && d.dispersion_norm[j] > c.min_disp)
        .collect();
    let mut order = pass;
    order.sort_by(|&a, &b| d.dispersion_norm[b].total_cmp(&d.dispersion_norm[a]).then(a.cmp(&b)));
    let mut out = vec![None; g];
    for (rank, &j) in order.iter().take(c.max_genes.unwrap_or(usize::MAX)).enumerate() {
        out[j] = Some(rank);
    }
    out
}

// ---------------------------------------------------------------------------------------------
// pearson_residuals

/// Variance (ddof=0) over cells of the analytic Pearson residuals
/// `(x - mu) / sqrt(mu + mu^2/theta)`, `mu = cell_total * gene_total / grand_total`,
/// clipped to +-sqrt(n_cells) (scanpy `flavor='pearson_residuals'`). Zero entries are included.
/// What PCA is computed on.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum PcaInput {
    /// log-normalized HVG columns, centered, unit variance, clipped (scanpy `scale` + `pca`)
    #[value(name = "scaled_log1p")]
    ScaledLog1p,
    /// analytic Pearson residuals of the HVG counts (cell and gene sums over the HVGs only, as in
    /// scanpy's `recipe_pearson_residuals`), clipped at +-sqrt(n_cells) and column-centered
    #[value(name = "pearson_residuals")]
    PearsonResiduals,
}

/// Dense cells x `cols.len()` matrix of Pearson residuals of the counts restricted to the genes
/// `cols` (indices into the gene axis, ascending), with columns centered (PCA input).
pub fn pearson_residual_matrix(rows: &Rows, cols: &[usize], theta: f64) -> Result<faer::Mat<f32>> {
    let n = rows.len();
    let h = cols.len();
    if n == 0 || h == 0 {
        bail!("pearson residuals: empty matrix");
    }
    let mut pos = std::collections::HashMap::with_capacity(h);
    for (c, &j) in cols.iter().enumerate() {
        pos.insert(j, c);
    }
    let mut gene_sum = vec![0f64; h];
    let mut cell_sum = vec![0f64; n];
    for (i, r) in rows.iter().enumerate() {
        for &(j, v) in r {
            if let Some(&c) = pos.get(&j) {
                gene_sum[c] += v as f64;
                cell_sum[i] += v as f64;
            }
        }
    }
    let grand: f64 = gene_sum.iter().sum();
    if grand <= 0.0 {
        bail!("pearson residuals: the HVG columns have no counts");
    }
    let clip = (n as f64).sqrt();
    let inv_theta = 1.0 / theta;
    let resid = |x: f64, mu: f64| -> f64 {
        if mu <= 0.0 {
            return 0.0;
        }
        ((x - mu) / (mu + mu * mu * inv_theta).sqrt()).clamp(-clip, clip)
    };
    let mut m = faer::Mat::<f32>::zeros(n, h);
    for (i, r) in rows.iter().enumerate() {
        let ci = cell_sum[i];
        for c in 0..h {
            m[(i, c)] = resid(0.0, ci * gene_sum[c] / grand) as f32;
        }
        for &(j, v) in r {
            if let Some(&c) = pos.get(&j) {
                m[(i, c)] = resid(v as f64, ci * gene_sum[c] / grand) as f32;
            }
        }
    }
    for c in 0..h {
        let mean = (0..n).map(|i| m[(i, c)] as f64).sum::<f64>() / n as f64;
        for i in 0..n {
            m[(i, c)] -= mean as f32;
        }
    }
    Ok(m)
}

pub fn pearson_residual_variance(rows: &Rows, g: usize, theta: f64, threads: usize) -> Result<Vec<f64>> {
    let n = rows.len();
    if n == 0 {
        bail!("no cells");
    }
    let mut gene_sum = vec![0f64; g];
    let mut cell_sum = vec![0f64; n];
    for (i, r) in rows.iter().enumerate() {
        for &(j, v) in r {
            gene_sum[j] += v as f64;
            cell_sum[i] += v as f64;
        }
    }
    let grand: f64 = gene_sum.iter().sum();
    if grand <= 0.0 {
        bail!("pearson_residuals: matrix has no counts");
    }
    let frac: Vec<f64> = gene_sum.iter().map(|s| s / grand).collect();
    let clip = (n as f64).sqrt();
    let inv_theta = 1.0 / theta;
    let resid = |x: f64, mu: f64| -> f64 {
        if mu <= 0.0 {
            return 0.0;
        }
        ((x - mu) / (mu + mu * mu * inv_theta).sqrt()).clamp(-clip, clip)
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?;
    let (sum, sq) = pool.install(|| {
        rows.par_iter()
            .zip(cell_sum.par_iter())
            .fold(
                || (vec![0f64; g], vec![0f64; g]),
                |(mut s, mut q), (r, &ci)| {
                    for j in 0..g {
                        let r0 = resid(0.0, ci * frac[j]);
                        s[j] += r0;
                        q[j] += r0 * r0;
                    }
                    for &(j, v) in r {
                        let mu = ci * frac[j];
                        let r0 = resid(0.0, mu);
                        let rv = resid(v as f64, mu);
                        s[j] += rv - r0;
                        q[j] += rv * rv - r0 * r0;
                    }
                    (s, q)
                },
            )
            .reduce(
                || (vec![0f64; g], vec![0f64; g]),
                |(mut s1, mut q1), (s2, q2)| {
                    for j in 0..g {
                        s1[j] += s2[j];
                        q1[j] += q2[j];
                    }
                    (s1, q1)
                },
            )
    });
    let nf = n as f64;
    Ok((0..g).map(|j| (sq[j] / nf - (sum[j] / nf).powi(2)).max(0.0)).collect())
}

// ---------------------------------------------------------------------------------------------
// loess_variance

/// seurat_v3 normalized variance per gene (scanpy `_highly_variable_genes_single_batch`).
pub fn loess_variance(rows: &Rows, stats: &[(f64, f64)], n: usize, span: f64) -> Vec<f64> {
    let g = stats.len();
    // Loess of log10(var) on log10(mean) over genes with var > 0.
    let pts: Vec<(f64, f64)> = (0..g)
        .filter(|&j| stats[j].1 > 0.0 && stats[j].0 > 0.0)
        .map(|j| (stats[j].0.log10(), stats[j].1.log10()))
        .collect();
    let kd = loess_interpolate(&pts, span);
    let nf = n as f64;
    let mut reg_std = vec![0f64; g];
    for j in 0..g {
        let (mean, _) = stats[j];
        let lm = if mean > 0.0 { mean.log10() } else { f64::NEG_INFINITY };
        let est = if mean > 0.0 { fit_at(&kd, lm) } else { f64::NAN };
        reg_std[j] = if est.is_finite() { 10f64.powf(est / 2.0) } else { 0.0 };
    }
    // Per-gene clip and sums of clipped counts.
    let mut sum_clip = vec![0f64; g];
    let mut sum_clip_sq = vec![0f64; g];
    for r in rows {
        for &(j, v) in r {
            let (mean, _) = stats[j];
            let clip = reg_std[j] * nf.sqrt() + mean;
            let c = (v as f64).min(clip);
            sum_clip[j] += c;
            sum_clip_sq[j] += c * c;
        }
    }
    (0..g)
        .map(|j| {
            let (mean, _) = stats[j];
            // Zero-count cells contribute 0 to sum_clip, so only nonzeros are accumulated above.
            if reg_std[j] == 0.0 {
                return f64::NAN;
            }
            let num = nf * mean * mean + sum_clip_sq[j] - 2.0 * mean * sum_clip[j];
            (num / (nf - 1.0)) / (reg_std[j] * reg_std[j])
        })
        .collect()
}

/// skmisc/loess `surface='interpolate'` for one predictor (Cleveland kd-tree + cubic Hermite blend).
///
/// Bounding box = data range expanded by 0.005·range per side (loessf.f ehg126).
/// Cells split at the median point until a cell holds ≤ fc = floor(n·span·0.2) points
/// (loessc.c nf/cell). Each cell vertex gets the local quadratic fit value and slope;
/// evaluation is the cubic Hermite blend between the two bracketing vertices (ehg128).
struct Kd {
    /// sorted vertex positions
    v: Vec<f64>,
    /// fitted value at each vertex
    val: Vec<f64>,
    /// slope at each vertex
    slope: Vec<f64>,
}

fn loess_interpolate(pts: &[(f64, f64)], span: f64) -> Kd {
    let n = pts.len();
    let mut xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
    xs.sort_by(|a, b| a.total_cmp(b));
    let (lo, hi) = (xs[0], xs[n - 1]);
    let margin = 0.005 * (hi - lo).max(1e-12);
    let fc = ((n as f64) * span * 0.2).floor().max(1.0) as usize;

    // Build split points recursively over the sorted data (loessf.f ehg124, d = 1).
    // A cell holding more than fc points is cut at the data value x(m) of the median element
    // m = (l + u) / 2 (1-based), moved by the smallest offset 0, +1, -1, +2, -2, ... that does not
    // separate equal values (ties never straddle a cut unless no such offset exists in the cell).
    // The cell [l, m] goes below the cut, [m + 1, u] above. A cut on a cell boundary makes a leaf.
    let mut cuts: Vec<f64> = vec![lo - margin, hi + margin];
    fn split(a: &[f64], cl: f64, ch: f64, fc: usize, cuts: &mut Vec<f64>) {
        let n = a.len();
        if n <= fc || n < 2 {
            return;
        }
        let (l, u) = (1i64, n as i64);
        let mut m = (l + u) / 2;
        let mut off = 0i64;
        loop {
            if m + off >= u || m + off < l {
                break;
            }
            if a[(m + off - 1) as usize] == a[(m + off) as usize] {
                off = -off;
                if off >= 0 {
                    off += 1;
                }
                continue;
            }
            m += off;
            break;
        }
        let mu = m as usize;
        let t = a[mu - 1];
        if t == cl || t == ch {
            return;
        }
        cuts.push(t);
        split(&a[..mu], cl, t, fc, cuts);
        split(&a[mu..], t, ch, fc, cuts);
    }
    split(&xs, lo - margin, hi + margin, fc, &mut cuts);
    cuts.sort_by(|a, b| a.total_cmp(b));
    cuts.dedup();

    // Vertex value and slope = local quadratic fit at each vertex.
    let val: Vec<f64> = cuts.iter().map(|&x0| local_quadratic_value(pts, x0, span)).collect();
    let slope: Vec<f64> = cuts.iter().map(|&x0| local_quadratic_slope(pts, x0, span)).collect();
    Kd { v: cuts, val, slope }
}

fn fit_at(kd: &Kd, x: f64) -> f64 {
    let n = kd.v.len();
    let x = x.clamp(kd.v[0], kd.v[n - 1]);
    let i = kd.v.partition_point(|&v| v <= x).clamp(1, n - 1);
    let (x0, x1) = (kd.v[i - 1], kd.v[i]);
    let h = (x - x0) / (x1 - x0);
    let d = x1 - x0;
    let phi0 = (1.0 - h).powi(2) * (1.0 + 2.0 * h);
    let phi1 = h * h * (3.0 - 2.0 * h);
    let psi0 = h * (1.0 - h).powi(2);
    let psi1 = h * h * (h - 1.0);
    phi0 * kd.val[i - 1] + phi1 * kd.val[i] + (psi0 * kd.slope[i - 1] + psi1 * kd.slope[i]) * d
}

/// Weighted local quadratic at x0 (tricube, q = floor(n·span) nearest points).
/// Returns (value, slope) at x0.
fn local_quadratic_fit(pts: &[(f64, f64)], x0: f64, span: f64) -> (f64, f64) {
    let n = pts.len();
    let q = ((span * n as f64).floor() as usize).clamp(3, n);
    let mut dist: Vec<f64> = pts.iter().map(|p| (p.0 - x0).abs()).collect();
    let mut sorted = dist.clone();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let h = sorted[q - 1].max(1e-12);
    let mut s = [[0f64; 3]; 3];
    let mut t = [0f64; 3];
    for (p, di) in pts.iter().zip(dist.iter_mut()) {
        let u = (*di / h).min(1.0);
        let w = (1.0 - u * u * u).powi(3);
        let dx = p.0 - x0;
        let basis = [1.0, dx, dx * dx];
        for r in 0..3 {
            t[r] += w * basis[r] * p.1;
            for c in 0..3 {
                s[r][c] += w * basis[r] * basis[c];
            }
        }
    }
    let b = solve3(s, t);
    (b[0], b[1])
}

fn local_quadratic_value(pts: &[(f64, f64)], x0: f64, span: f64) -> f64 {
    local_quadratic_fit(pts, x0, span).0
}

fn local_quadratic_slope(pts: &[(f64, f64)], x0: f64, span: f64) -> f64 {
    local_quadratic_fit(pts, x0, span).1
}

fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    // Gaussian elimination with partial pivoting; singular → zeros (falls back to 0 intercept).
    let mut m = [[0f64; 4]; 3];
    for r in 0..3 {
        m[r][..3].copy_from_slice(&a[r]);
        m[r][3] = b[r];
    }
    for col in 0..3 {
        let piv = (col..3).max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs())).unwrap();
        m.swap(col, piv);
        if m[col][col].abs() < 1e-300 {
            return [0.0; 3];
        }
        for r in col + 1..3 {
            let f = m[r][col] / m[col][col];
            for c in col..4 {
                m[r][c] -= f * m[col][c];
            }
        }
    }
    let mut x = [0f64; 3];
    for r in (0..3).rev() {
        let s: f64 = (r + 1..3).map(|c| m[r][c] * x[c]).sum();
        x[r] = (m[r][3] - s) / m[r][r];
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args() -> HvgArgs {
        HvgArgs::default()
    }

    #[test]
    fn default_is_loess_variance_not_explicit() {
        let r = args().resolve().unwrap();
        assert_eq!(r.spec, Spec::LoessVariance { span: 0.3 });
        assert!(!r.explicit);
    }

    #[test]
    fn presets_bundle_parameters_and_flags_override() {
        let mut a = args();
        a.hvg_preset = Some(Preset::CellRanger);
        let r = a.resolve().unwrap();
        assert!(r.explicit);
        match r.spec {
            Spec::BinnedDispersion { p, cutoffs } => {
                assert_eq!((p.n_bins, p.binning, p.norm, p.scale), (20, Binning::Quantile, DispNorm::Mad, Scale::Linear));
                assert!(cutoffs.is_none());
            }
            s => panic!("{s:?}"),
        }
        a.hvg_n_bins = Some(10);
        a.hvg_scale = Some(Scale::Log);
        match a.resolve().unwrap().spec {
            Spec::BinnedDispersion { p, .. } => assert_eq!((p.n_bins, p.scale, p.binning), (10, Scale::Log, Binning::Quantile)),
            s => panic!("{s:?}"),
        }
        let mut s = args();
        s.hvg_preset = Some(Preset::Seurat);
        match s.resolve().unwrap().spec {
            Spec::BinnedDispersion { p, .. } => assert_eq!((p.binning, p.norm, p.scale), (Binning::Width, DispNorm::ZScore, Scale::Log)),
            s => panic!("{s:?}"),
        }
    }

    #[test]
    fn conflicting_or_foreign_flags_are_rejected() {
        let mut a = args();
        a.hvg_preset = Some(Preset::Seurat);
        a.hvg_method = Some(Method::LoessVariance);
        assert!(a.resolve().is_err());
        let mut b = args();
        b.hvg_theta = Some(50.0);
        assert!(b.resolve().is_err(), "theta with default loess_variance");
        let mut c = args();
        c.hvg_method = Some(Method::PearsonResiduals);
        c.hvg_span = Some(0.5);
        assert!(c.resolve().is_err());
        let mut d = args();
        d.hvg_span = Some(1.5);
        assert!(d.resolve().is_err());
    }

    #[test]
    fn any_cutoff_enters_cutoff_mode_with_defaults() {
        let mut a = args();
        a.hvg_preset = Some(Preset::Seurat);
        a.hvg_min_disp = Some(1.0);
        match a.resolve().unwrap().spec {
            Spec::BinnedDispersion { cutoffs: Some(c), .. } => {
                assert_eq!((c.min_mean, c.max_mean, c.min_disp), (0.0125, 3.0, 1.0));
            }
            s => panic!("{s:?}"),
        }
    }

    #[test]
    fn pearson_residual_variance_hand_computed() {
        // [[2,0],[0,2]]: all totals 2, grand 4, mu = 1 everywhere; residuals +-1/sqrt(1.01).
        let rows: Vec<Vec<(usize, f32)>> = vec![vec![(0, 2.0)], vec![(1, 2.0)]];
        let v = pearson_residual_variance(&rows, 2, 100.0, 1).unwrap();
        for x in v {
            assert!((x - 1.0 / 1.01).abs() < 1e-12, "{x}");
        }
    }

    #[test]
    fn pearson_residuals_are_clipped_at_sqrt_n() {
        // One huge count among many zeros: raw residual far above sqrt(n)=sqrt(4)=2.
        let rows: Vec<Vec<(usize, f32)>> = vec![vec![(0, 1000.0), (1, 1.0)], vec![(1, 1.0)], vec![(1, 1.0)], vec![(1, 1.0)]];
        let v = pearson_residual_variance(&rows, 2, 100.0, 2).unwrap();
        // gene 0: cell 0 residual clipped to 2, others -mu/sqrt(...) small negative; variance bounded by clip^2.
        assert!(v[0] <= 4.0 && v[0] > 0.0, "{}", v[0]);
    }

    #[test]
    fn width_bins_follow_pandas_cut() {
        let p = DispersionParams { n_bins: 4, binning: Binning::Width, norm: DispNorm::ZScore, scale: Scale::Linear };
        // means 0..=4 -> edges 0,1,2,3,4 with outer widening 0.004
        let e = bin_edges(&[0.0, 1.0, 2.0, 3.0, 4.0], &p);
        assert_eq!(e.len(), 5);
        assert!((e[0] + 0.004).abs() < 1e-12 && (e[4] - 4.004).abs() < 1e-12 && (e[2] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn quantile_bins_follow_numpy_percentile() {
        let p = DispersionParams { n_bins: 20, binning: Binning::Quantile, norm: DispNorm::Mad, scale: Scale::Linear };
        let means: Vec<f64> = (0..101).map(|x| x as f64).collect();
        let e = bin_edges(&means, &p);
        // percentiles 10,15,..,100 of 0..=100 are the same numbers; plus -inf/+inf
        assert_eq!(e.len(), 21);
        assert!(e[0].is_infinite() && e[20].is_infinite());
        assert!((e[1] - 10.0).abs() < 1e-12 && (e[19] - 100.0).abs() < 1e-12);
    }

    #[test]
    fn binned_dispersion_hand_computed_zscore_and_mad() {
        // 4 genes, 1 bin (n_bins=1): linear scale, dispersion = var/mean = 1,2,3,10.
        let stats = [(1.0, 1.0), (1.0, 2.0), (2.0, 6.0), (1.0, 10.0)];
        let z = binned_dispersion(&stats, &DispersionParams { n_bins: 1, binning: Binning::Width, norm: DispNorm::ZScore, scale: Scale::Linear });
        // mean 4, sd = sqrt(((9+4+1+36))/3) = sqrt(50/3)
        let sd = (50.0f64 / 3.0).sqrt();
        for (j, d) in [1.0, 2.0, 3.0, 10.0].iter().enumerate() {
            assert!((z.dispersion_norm[j] - (d - 4.0) / sd).abs() < 1e-12);
        }
        let m = binned_dispersion(&stats, &DispersionParams { n_bins: 1, binning: Binning::Quantile, norm: DispNorm::Mad, scale: Scale::Linear });
        // quantile with n_bins=1 has no inner edges: one bin. median 2.5, |dev| = 1.5,.5,.5,7.5 -> median 1.0
        let mad = 1.0 / 0.6744897501960817 + 1e-12;
        for (j, d) in [1.0, 2.0, 3.0, 10.0].iter().enumerate() {
            assert!((m.dispersion_norm[j] - (d - 2.5) / mad).abs() < 1e-9);
        }
    }

    #[test]
    fn log_scale_zero_dispersion_is_nan_and_never_ranks() {
        let stats = [(1.0, 0.0), (1.0, 2.0), (1.0, 4.0)];
        let d = binned_dispersion(&stats, &DispersionParams { n_bins: 1, binning: Binning::Width, norm: DispNorm::ZScore, scale: Scale::Log });
        assert!(d.dispersion_norm[0].is_nan());
        let r = rank_top(&d.dispersion_norm, 3);
        let want: Vec<Option<usize>> = vec![None, Some(1), Some(0)];
        assert_eq!(r, want);
    }

    #[test]
    fn merge_batches_orders_by_batch_count_then_median_rank() {
        // 5 genes, 2 batches, n_top = 2.
        // batch0 scores: g0 9, g1 8, g2 7, g3 1, g4 NaN  -> ranks g0 0, g1 1, g2 2, g3 3
        // batch1 scores: g0 1, g1 9, g2 8, g3 7, g4 6    -> ranks g1 0, g2 1, g3 2, g4 3, g0 4
        let b0 = vec![9.0, 8.0, 7.0, 1.0, f64::NAN];
        let b1 = vec![1.0, 9.0, 8.0, 7.0, 6.0];
        let (rank, nb, med) = merge_batches(&[b0, b1], 2);
        assert_eq!(nb, vec![1, 2, 1, 0, 0]); // g1 is in the top 2 of both batches
        assert_eq!(med[0], 2.0); // median of {0, 4}
        assert_eq!(med[1], 0.5); // {1, 0}
        assert_eq!(med[3], 2.5); // {3, 2}
        assert!(med[4] == 3.0); // only batch1 ranks g4
        // order: g1 (2 batches), then g0 (1 batch, med 2.0) and g2 (1 batch, med 1.5) -> g2 first
        assert_eq!(rank, vec![None, Some(0), Some(1), None, None]);
    }

    #[test]
    fn single_batch_merge_equals_plain_top_n() {
        let s = vec![3.0, 9.0, f64::NAN, 5.0, 7.0];
        let (rank, nb, _) = merge_batches(&[s.clone()], 3);
        assert_eq!(rank, rank_top(&s, 3));
        assert_eq!(nb, vec![0, 1, 0, 1, 1]);
    }

    #[test]
    fn batch_file_is_parsed_with_optional_header_and_missing_labels_fail() {
        let dir = std::env::temp_dir().join(format!("hvg_batch_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = dir.join("b.tsv");
        std::fs::write(&f, "barcode\tbatch\nA\tx\nB\ty\nC\tx\n").unwrap();
        let bcs: Vec<String> = ["C", "A", "B"].iter().map(|s| s.to_string()).collect();
        let (idx, names) = read_batch_file(&f, &bcs).unwrap();
        assert_eq!((idx, names), (vec![0, 0, 1], vec!["x".to_string(), "y".to_string()]));
        let more: Vec<String> = ["A", "Z"].iter().map(|s| s.to_string()).collect();
        assert!(read_batch_file(&f, &more).is_err());
        std::fs::write(&f, "A\tx\nA\ty\n").unwrap();
        assert!(read_batch_file(&f, &bcs[1..2]).is_err(), "duplicate barcode");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn batched_selection_on_reference_matrix_with_one_batch_matches_plain() {
        let r = load_ref();
        let spec = Spec::PearsonResiduals { theta: 100.0 };
        let plain = select(&spec, &r.rows, &totals(&r), 1e4, r.g, 60, 1).unwrap();
        let batch = vec![0usize; r.rows.len()];
        let b = select_batched(&spec, &r.rows, &totals(&r), 1e4, r.g, 60, 1, &batch, 1).unwrap();
        assert_eq!(selected(&plain.rank), selected(&b.rank));
        assert_eq!(b.n_batches_selected.as_ref().unwrap().iter().filter(|&&x| x == 1).count(), 60);
    }

    #[test]
    fn pearson_residual_matrix_hand_computed_and_centered() {
        // [[2,0],[0,2]] over both genes: residuals +-1/sqrt(1.01); already column-centered.
        let rows: Vec<Vec<(usize, f32)>> = vec![vec![(0, 2.0)], vec![(1, 2.0)]];
        let m = pearson_residual_matrix(&rows, &[0, 1], 100.0).unwrap();
        let a = (1.0f64 / 1.01f64.sqrt()) as f32;
        assert!((m[(0, 0)] - a).abs() < 1e-6 && (m[(1, 0)] + a).abs() < 1e-6);
        assert!((m[(0, 1)] + a).abs() < 1e-6 && (m[(1, 1)] - a).abs() < 1e-6);
        // restricting to gene 1 only: sums come from that gene alone, columns still centered
        let m1 = pearson_residual_matrix(&rows, &[1], 100.0).unwrap();
        let mean: f32 = (0..2).map(|i| m1[(i, 0)]).sum::<f32>() / 2.0;
        assert!(mean.abs() < 1e-6);
    }

    #[test]
    fn pearson_residual_matrix_matches_scanpy_reference_variances() {
        // variance (ddof=0) of the matrix columns over all genes equals the residual variances
        // used for selection (centering does not change it).
        let r = load_ref();
        let all: Vec<usize> = (0..r.g).collect();
        let m = pearson_residual_matrix(&r.rows, &all, 100.0).unwrap();
        let n = r.rows.len() as f64;
        let var: Vec<f64> = (0..r.g).map(|c| (0..r.rows.len()).map(|i| (m[(i, c)] as f64).powi(2)).sum::<f64>() / n).collect();
        assert_close("matrix col var", &var, &r.cols["pearson_residual_variances"], 1e-4);
    }

    #[test]
    fn cutoffs_rank_by_normalized_dispersion() {
        let d = Dispersion {
            mean: vec![0.5, 0.5, 5.0, 0.001],
            dispersion: vec![0.0; 4],
            dispersion_norm: vec![1.0, 2.0, 9.0, 9.0],
        };
        let r = select_by_cutoffs(&d, &Cutoffs { min_mean: 0.0125, max_mean: 3.0, min_disp: 0.5, max_genes: None });
        assert_eq!(r, vec![Some(1), Some(0), None, None]);
        let capped = select_by_cutoffs(&d, &Cutoffs { min_mean: 0.0125, max_mean: 3.0, min_disp: 0.5, max_genes: Some(1) });
        assert_eq!(capped, vec![None, Some(0), None, None]);
    }

    // ---- scanpy 1.12.5 reference (rust/testdata/make_hvg_ref.py) ----

    struct Ref {
        rows: Vec<Vec<(usize, f32)>>,
        g: usize,
        cols: std::collections::HashMap<String, Vec<f64>>,
        sets: std::collections::HashMap<String, Vec<usize>>,
    }

    fn load_ref() -> Ref {
        let txt = include_str!("../testdata/hvg_ref.txt");
        let mut rows = Vec::new();
        let mut g = 0;
        let mut cols = std::collections::HashMap::new();
        let mut sets = std::collections::HashMap::new();
        for line in txt.lines() {
            let f: Vec<&str> = line.split(' ').collect();
            match f[0] {
                "dims" => {
                    rows = vec![Vec::new(); f[1].parse().unwrap()];
                    g = f[2].parse().unwrap();
                }
                "x" => rows[f[1].parse::<usize>().unwrap()].push((f[2].parse().unwrap(), f[3].parse().unwrap())),
                "col" => {
                    cols.insert(f[1].to_string(), f[2..].iter().map(|x| x.parse::<f64>().unwrap()).collect());
                }
                "set" => {
                    sets.insert(f[1].to_string(), f[2..].iter().map(|x| x.parse().unwrap()).collect());
                }
                _ => {}
            }
        }
        for r in rows.iter_mut() {
            r.sort_by_key(|x| x.0);
        }
        Ref { rows, g, cols, sets }
    }

    fn totals(r: &Ref) -> Vec<f64> {
        r.rows.iter().map(|row| row.iter().map(|x| x.1 as f64).sum()).collect()
    }

    fn selected(rank: &[Option<usize>]) -> Vec<usize> {
        (0..rank.len()).filter(|&j| rank[j].is_some()).collect()
    }

    fn assert_close(name: &str, got: &[f64], want: &[f64], rtol: f64) {
        assert_eq!(got.len(), want.len(), "{name} length");
        for (j, (a, b)) in got.iter().zip(want).enumerate() {
            if a.is_nan() || b.is_nan() {
                assert!(a.is_nan() && b.is_nan(), "{name}[{j}]: {a} vs {b}");
            } else {
                assert!((a - b).abs() <= rtol * (1.0 + b.abs()), "{name}[{j}]: {a} vs {b}");
            }
        }
    }

    #[test]
    fn loess_variance_matches_scanpy_seurat_v3() {
        let r = load_ref();
        let sel = select(&Spec::LoessVariance { span: 0.3 }, &r.rows, &totals(&r), 1e4, r.g, 60, 1).unwrap();
        let got = sel.variances_norm.unwrap();
        let want = &r.cols["v3_variances_norm"];
        let worst = got.iter().zip(want).filter(|(a, b)| a.is_finite() && b.is_finite()).map(|(a, b)| (a - b).abs() / b.abs()).fold(0.0, f64::max);
        // The kd-tree (tie-aware median cuts at data values) reproduces skmisc loess; what is left
        // is the float32 storage of scanpy's variances_norm.
        assert!(worst < 1e-5, "worst relative difference {worst}");
        assert_eq!(selected(&sel.rank), r.sets["v3_top"]);
    }

    fn disp_spec(preset: Preset) -> Spec {
        let mut a = HvgArgs::default();
        a.hvg_preset = Some(preset);
        a.resolve().unwrap().spec
    }

    #[test]
    fn binned_dispersion_matches_scanpy_seurat_and_cell_ranger() {
        let r = load_ref();
        for (preset, key) in [(Preset::Seurat, "seurat"), (Preset::CellRanger, "cell_ranger")] {
            let sel = select(&disp_spec(preset), &r.rows, &totals(&r), 1e4, r.g, 60, 1).unwrap();
            let col = |n: &str| sel.columns.iter().find(|c| c.0 == n).unwrap().1.clone();
            assert_close(&format!("{key} dispersions"), &col("dispersions"), &r.cols[&format!("{key}_dispersions")], 1e-4);
            assert_close(&format!("{key} dispersions_norm"), &col("dispersions_norm"), &r.cols[&format!("{key}_dispersions_norm")], 1e-3);
            assert_eq!(selected(&sel.rank), r.sets[&format!("{key}_top")], "{key} top set");
        }
    }

    #[test]
    fn binned_dispersion_cutoff_mode_matches_scanpy_default_cutoffs() {
        let r = load_ref();
        let mut a = HvgArgs::default();
        a.hvg_preset = Some(Preset::Seurat);
        a.hvg_min_mean = Some(0.0125);
        let spec = a.resolve().unwrap().spec;
        let sel = select(&spec, &r.rows, &totals(&r), 1e4, r.g, 60, 1).unwrap();
        assert_eq!(selected(&sel.rank), r.sets["seurat_cutoffs"]);
    }

    #[test]
    fn pearson_residual_variance_matches_scanpy() {
        let r = load_ref();
        let sel = select(&Spec::PearsonResiduals { theta: 100.0 }, &r.rows, &totals(&r), 1e4, r.g, 60, 2).unwrap();
        assert_close("residual_variances", &sel.columns[0].1, &r.cols["pearson_residual_variances"], 1e-4);
        assert_eq!(selected(&sel.rank), r.sets["pearson_top"]);
    }
}
