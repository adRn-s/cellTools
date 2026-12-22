//! cellDoublet-amulet-rs: AMULET-style ATAC doublet detection from a fragments file.
//!
//! Counts, per cell, the genomic loci covered by three or more fragments (impossible in a diploid
//! singlet apart from artefacts), compares the count with a depth-aware Poisson null fitted on all
//! cells and calls Benjamini-Hochberg q <= `--q-threshold`. Uses only the fragments of the cells in
//! the store: no clustering, labels or other downstream results.

use anndata::{AnnData, AnnDataOp, AxisArraysOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use celltools_graph::amulet::{bh, count_overlap_loci, fit_null, fit_par, model_loglik, model_sf, parse_min_fragments, poisson_sf, select_by_expected, trimmed, MinFragments, NullModel};
use celltools_graph::doublet_io::{sidecar, write_subset};
use clap::{Parser, ValueEnum};
use celltools_graph::verbosity::{Verbosity, VerbosityArg};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

#[derive(Copy, Clone, Debug, ValueEnum, PartialEq)]
enum NullArg {
    /// Pick poisson, nb2 or nb1 by AIC on the non-outlier cells.
    Auto,
    /// variance = mean.
    Poisson,
    /// negative binomial, variance = mean + phi mean^2.
    Nb2,
    /// quasi-Poisson, variance = mean (1 + d).
    Nb1,
}

#[derive(Parser, Debug)]
#[command(
    name = "cellDoublet-amulet",
    about = "AMULET-style ATAC doublet detection from a fragments file",
    long_about = "AMULET-style ATAC doublet detection (Thibodeau et al. 2021): counts, per cell, the genomic loci \
covered by three or more fragments on the autosomes, fits a Poisson null whose mean scales with the cell's \
fragment count (ln mu = a + b ln n, refitted without the strongest outliers) and calls Benjamini-Hochberg \
q <= --q-threshold. The fragments file (10x fragments.tsv[.gz]) must be sorted by chromosome. Only barcodes \
present in the input store are read.\n\n\
Writes <output> (kept cells), <output stem>.doublets.zarr (removed cells; always written), \
<output stem>.doublet_scores.tsv (barcode, doublet_score = -log10 p, predicted_doublet) and \
<output stem>.doublet_overlaps.tsv (per-cell fragments, overlap loci, expected loci, p, q). Cells with fewer than \
--min-fragments fragments are not scored: they stay in <output> with a NaN score. With --min-fragments auto the \
cells scored are those whose expected overlap loci under the fitted null reach --min-expected-loci (default 1): a cell that \
expects almost no loci cannot show a significant excess and only dilutes the Benjamini-Hochberg correction."
)]
struct Args {
    #[arg(short, long, help = "AnnData zarr whose obs_names are the cell barcodes (e.g. from cellCountMatrix-atac)")]
    input: PathBuf,
    #[arg(short, long, help = "fragments.tsv or fragments.tsv.gz (sorted by chromosome)")]
    fragments: PathBuf,
    #[arg(short, long, help = "output zarr with the kept cells; sidecars use its stem")]
    output: PathBuf,
    #[arg(long, default_value_t = 0.01, help = "call doublets at BH q <= this")]
    q_threshold: f64,
    #[arg(long, default_value = "500", help = "cells with fewer counted fragments are not scored: a number, or auto (score only the cells whose expected overlap loci under the fitted null reach --min-expected-loci)")]
    min_fragments: String,
    #[arg(long, default_value_t = 1.0, help = "--min-fragments auto: minimum expected overlap loci of a scored cell")]
    min_expected_loci: f64,
    #[arg(long, default_value_t = 900, help = "ignore fragments longer than this (bp)")]
    max_fragment_length: u32,
    #[arg(long, value_enum, default_value = "auto", help = "distribution of the locus count under the null")]
    null: NullArg,
    #[arg(long, default_value_t = 0.9, help = "fraction of non-outlier cells (lowest Pearson residual) used to fit the dispersion, in (0, 1]")]
    trim: f64,
    #[arg(long, help = "fix the dispersion (phi for nb2, d for nb1) instead of estimating it")]
    dispersion: Option<f64>,
    #[arg(long, help = "BED of regions to ignore (fragments overlapping them are dropped)")]
    blacklist: Option<PathBuf>,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellDoublet-amulet: {e:#}");
        std::process::exit(1);
    }
}

/// Autosome: the name without a leading "chr" is a plain integer.
fn is_autosome(chrom: &str) -> bool {
    let c = chrom.strip_prefix("chr").unwrap_or(chrom);
    !c.is_empty() && c.bytes().all(|b| b.is_ascii_digit())
}

/// Per-chromosome merged blacklist intervals, sorted.
fn read_blacklist(path: &Path) -> Result<HashMap<String, Vec<(u32, u32)>>> {
    let mut m: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
    for l in BufReader::new(std::fs::File::open(path).with_context(|| path.display().to_string())?).lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 3 || l.starts_with('#') {
            continue;
        }
        m.entry(f[0].to_string()).or_default().push((f[1].parse()?, f[2].parse()?));
    }
    for v in m.values_mut() {
        v.sort_unstable();
        let mut merged: Vec<(u32, u32)> = Vec::new();
        for &(s, e) in v.iter() {
            match merged.last_mut() {
                Some(l) if s <= l.1 => l.1 = l.1.max(e),
                _ => merged.push((s, e)),
            }
        }
        *v = merged;
    }
    Ok(m)
}

fn blacklisted(bl: &[(u32, u32)], s: u32, e: u32) -> bool {
    // first interval ending after s; it overlaps iff it starts before e
    let i = bl.partition_point(|&(_, be)| be <= s);
    i < bl.len() && bl[i].0 < e
}

struct Fit {
    ol: Vec<f64>,
    mu: Vec<f64>,
    ca: f64,
    cb: f64,
    model: NullModel,
    par: f64,
    /// The `--null auto` model comparison, empty for a fixed model.
    aic: String,
}

/// Fit the depth-aware null on the `scored` cells: the depth exponent without the outliers, then the
/// dispersion and (for `--null auto`) the model by AIC.
fn fit_model(a: &Args, n_frag: &[u64], n_loci: &[u64], scored: &[usize]) -> Result<Fit> {
    let nf: Vec<f64> = scored.iter().map(|&i| n_frag[i] as f64).collect();
    let ol: Vec<f64> = scored.iter().map(|&i| n_loci[i] as f64).collect();
    // Doublets also carry more fragments, so a free depth exponent fitted on all cells would absorb them.
    // Find the outliers first with a linear-in-depth null (mu = c n), then fit the exponent without them.
    let c = ol.iter().sum::<f64>() / nf.iter().sum::<f64>();
    let mut use_: Vec<bool> = (0..scored.len()).map(|j| poisson_sf(ol[j] as u64, c * nf[j]) >= 1e-3).collect();
    let mut model = match a.null {
        NullArg::Poisson => NullModel::Poisson,
        NullArg::Nb1 => NullModel::Nb1,
        NullArg::Nb2 | NullArg::Auto => NullModel::Nb2, // auto starts from nb2 to find the outliers
    };
    let mut fit = None;
    let mut par = 0.0;
    for _round in 0..3 {
        let Some((ca, cb)) = fit_null(&nf, &ol, &use_) else {
            bail!("no overlapping loci found in the scored cells: cannot fit the null (is this a fragments file of these cells?)");
        };
        fit = Some((ca, cb));
        let mu: Vec<f64> = nf.iter().map(|&v| (ca + cb * v.ln()).exp()).collect();
        // real counts are overdispersed relative to Poisson (repeats, mappability): estimate the dispersion from
        // the cells that are not outliers, then re-test every cell against that null
        par = a.dispersion.unwrap_or_else(|| fit_par(model, &ol, &mu, &use_, a.trim));
        for j in 0..scored.len() {
            use_[j] = model_sf(model, ol[j] as u64, mu[j], par) >= 1e-3;
        }
    }
    let (ca, cb) = fit.unwrap();
    let mu: Vec<f64> = nf.iter().map(|&v| (ca + cb * v.ln()).exp()).collect();
    let mut aic_note = String::new();
    if a.null == NullArg::Auto {
        // compare the candidates on the same non-outlier cells; Poisson has no parameter, the others one
        let set = trimmed(&ol, &mu, &use_, a.trim);
        let mut best = (f64::INFINITY, NullModel::Poisson, 0.0);
        let mut table = String::new();
        for m in [NullModel::Poisson, NullModel::Nb2, NullModel::Nb1] {
            let pm = if m == NullModel::Poisson { 0.0 } else { a.dispersion.unwrap_or_else(|| fit_par(m, &ol, &mu, &use_, a.trim)) };
            let k = if m == NullModel::Poisson { 0.0 } else { 1.0 };
            let aic = 2.0 * k - 2.0 * model_loglik(m, &ol, &mu, pm, &set);
            table.push_str(&format!(" {m:?} {aic:.1} (par {pm:.3});"));
            if aic < best.0 {
                best = (aic, m, pm);
            }
        }
        aic_note = format!("cellDoublet-amulet: --null auto, AIC:{table} chose {:?}", best.1);
        model = best.1;
        par = best.2;
    }
    Ok(Fit { ol, mu, ca, cb, model, par, aic: aic_note })
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellDoublet-amulet", a.verbose.count);
    if !(a.q_threshold > 0.0 && a.q_threshold < 1.0) {
        bail!("--q-threshold must be in (0, 1) (got {})", a.q_threshold);
    }
    let doublets_out = sidecar(&a.output, "doublets.zarr");
    if [a.output.as_path(), doublets_out.as_path()].contains(&a.input.as_path()) {
        bail!("--input must differ from the output stores");
    }
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open(&a.input).context("open input zarr")?).context("open AnnData")?;
    v.lap("read store");
    let names = ad.obs_names().into_vec();
    let n = names.len();
    let index: HashMap<&str, usize> = names.iter().enumerate().map(|(i, b)| (b.as_str(), i)).collect();
    let blacklist = match &a.blacklist {
        Some(p) => read_blacklist(p)?,
        None => HashMap::new(),
    };

    // ---- stream the fragments chromosome by chromosome -----------------------------------------
    let file = std::fs::File::open(&a.fragments).with_context(|| a.fragments.display().to_string())?;
    let gz = a.fragments.extension().is_some_and(|e| e == "gz");
    let reader: Box<dyn BufRead> = if gz { Box::new(BufReader::new(MultiGzDecoder::new(file))) } else { Box::new(BufReader::new(file)) };
    let mut n_frag = vec![0u64; n];
    let mut n_loci = vec![0u64; n];
    let mut cur_chrom = String::new();
    let mut seen: HashSet<String> = HashSet::new();
    let mut buf: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n];
    let mut skip = false;
    let mut matched: HashSet<usize> = HashSet::new();
    let flush = |buf: &mut Vec<Vec<(u32, u32)>>, n_frag: &mut Vec<u64>, n_loci: &mut Vec<u64>| {
        let counts: Vec<(u64, u32)> = buf.par_iter_mut().map(|f| (f.len() as u64, count_overlap_loci(f))).collect();
        for (i, (nf, nl)) in counts.into_iter().enumerate() {
            n_frag[i] += nf;
            n_loci[i] += nl as u64;
        }
        buf.iter_mut().for_each(Vec::clear);
    };
    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let mut f = line.split('\t');
        let (Some(chrom), Some(s), Some(e), Some(bc)) = (f.next(), f.next(), f.next(), f.next()) else {
            bail!("malformed fragments line: {line}");
        };
        if chrom != cur_chrom {
            flush(&mut buf, &mut n_frag, &mut n_loci);
            if !seen.insert(chrom.to_string()) {
                bail!("fragments file is not sorted by chromosome ({chrom} appears again after {cur_chrom})");
            }
            cur_chrom = chrom.to_string();
            skip = !is_autosome(chrom);
        }
        if skip {
            continue;
        }
        let Some(&ci) = index.get(bc) else { continue };
        let (s, e): (u32, u32) = (s.parse().context("fragment start")?, e.parse().context("fragment end")?);
        if e <= s || e - s > a.max_fragment_length {
            continue;
        }
        if blacklist.get(chrom).is_some_and(|bl| blacklisted(bl, s, e)) {
            continue;
        }
        matched.insert(ci);
        buf[ci].push((s, e));
    }
    flush(&mut buf, &mut n_frag, &mut n_loci);
    v.lap("stream fragments");
    if matched.is_empty() {
        bail!("none of the {n} barcodes of {} has an autosomal fragment in {} (barcode naming mismatch?)", a.input.display(), a.fragments.display());
    }
    if seen.is_empty() {
        bail!("no fragments read from {}", a.fragments.display());
    }

    // ---- null model, p and q -----------------------------------------------------------------------
    if !(a.trim > 0.0 && a.trim <= 1.0) {
        bail!("--trim must be in (0, 1] (got {})", a.trim);
    }
    if let Some(d) = a.dispersion {
        if d < 0.0 {
            bail!("--dispersion must be >= 0");
        }
    }
    if !(a.min_expected_loci > 0.0 && a.min_expected_loci.is_finite()) {
        bail!("--min-expected-loci must be > 0 (got {})", a.min_expected_loci);
    }
    let min_frag = parse_min_fragments(&a.min_fragments).map_err(anyhow::Error::msg)?;
    v.medium(format_args!("{n} barcodes, {} matched, {} chromosomes, min-fragments {}", matched.len(), seen.iter().filter(|c| is_autosome(c)).count(), a.min_fragments));
    let (scored, fit) = match min_frag {
        MinFragments::Fixed(m) => {
            let scored: Vec<usize> = (0..n).filter(|&i| n_frag[i] >= m && n_frag[i] > 0).collect();
            if scored.len() < 20 {
                bail!("only {} of {n} cells have >= --min-fragments {m} counted fragments (need at least 20)", scored.len());
            }
            let fit = fit_model(&a, &n_frag, &n_loci, &scored)?;
            (scored, fit)
        }
        MinFragments::Auto => {
            // The null is fitted on the scored cells and the scored cells are those that expect enough loci under
            // the null: iterate from all cells with a fragment until the set stops changing.
            let mut scored: Vec<usize> = (0..n).filter(|&i| n_frag[i] > 0).collect();
            let mut fit = None;
            for round in 0..10 {
                if scored.len() < 20 {
                    bail!("--min-fragments auto: only {} cells expect >= {} overlap loci (need at least 20); lower --min-expected-loci or use a number", scored.len(), a.min_expected_loci);
                }
                let f = fit_model(&a, &n_frag, &n_loci, &scored)?;
                let next = select_by_expected(&n_frag, f.ca, f.cb, a.min_expected_loci);
                let stable = next == scored;
                fit = Some(f);
                if stable || round == 9 {
                    break;
                }
                scored = next;
            }
            let f = fit.expect("at least one round ran");
            // `scored` is the set `f` was fitted on: the loop stops on a stable set or keeps the last fitted one
            let cut = scored.iter().map(|&i| n_frag[i]).min().unwrap_or(0);
            eprintln!(
                "cellDoublet-amulet: --min-fragments auto: {} of {n} cells expect >= {} overlap loci under the fitted null (smallest scored cell has {cut} fragments)",
                scored.len(),
                a.min_expected_loci
            );
            (scored, f)
        }
    };
    if !fit.aic.is_empty() {
        eprintln!("{}", fit.aic);
    }
    let Fit { ol, mu, ca, cb, model, par, .. } = fit;
    let p: Vec<f64> = (0..scored.len()).map(|j| model_sf(model, ol[j] as u64, mu[j], par)).collect();
    let q = bh(&p);
    v.lap("null model and p-values");

    let mut score = vec![f64::NAN; n];
    let mut pred = vec![false; n];
    let mut qv = vec![f64::NAN; n];
    let mut pv = vec![f64::NAN; n];
    let mut muv = vec![f64::NAN; n];
    for (j, &i) in scored.iter().enumerate() {
        score[i] = -p[j].max(1e-300).log10();
        pred[i] = q[j] <= a.q_threshold;
        qv[i] = q[j];
        pv[i] = p[j];
        muv[i] = mu[j];
    }
    let n_dbl = pred.iter().filter(|&&x| x).count();
    eprintln!(
        "cellDoublet-amulet: {} chromosomes, {} of {} cells matched; null ln(mu) = {:.3} + {:.3} ln(n), {:?} parameter {:.3}; {} scored cells ({} not scored); {} doublets at q <= {} ({:.2}%)",
        seen.iter().filter(|c| is_autosome(c)).count(),
        matched.len(),
        n,
        ca,
        cb,
        model,
        par,
        scored.len(),
        n - scored.len(),
        n_dbl,
        a.q_threshold,
        100.0 * n_dbl as f64 / scored.len() as f64
    );

    // ---- outputs ------------------------------------------------------------------------------------
    {
        let path = sidecar(&a.output, "doublet_scores.tsv");
        let mut f = std::io::BufWriter::new(std::fs::File::create(&path).with_context(|| path.display().to_string())?);
        writeln!(f, "barcode\tdoublet_score\tpredicted_doublet")?;
        for i in 0..n {
            writeln!(f, "{}\t{}\t{}", names[i], score[i], pred[i])?;
        }
        let path = sidecar(&a.output, "doublet_overlaps.tsv");
        let mut f = std::io::BufWriter::new(std::fs::File::create(&path).with_context(|| path.display().to_string())?);
        writeln!(f, "barcode\tn_fragments\tn_overlap_loci\texpected_loci\tp_value\tq_value")?;
        for i in 0..n {
            writeln!(f, "{}\t{}\t{}\t{}\t{}\t{}", names[i], n_frag[i], n_loci[i], muv[i], pv[i], qv[i])?;
        }
    }
    v.lap("write outputs");
    let graphs = ad.obsp().keys();
    if !graphs.is_empty() {
        eprintln!("cellDoublet-amulet: warning: obsp {:?} not carried to the outputs (graphs over a cell subset are stale); rerun cellNeighbors on the kept store", graphs);
    }
    let kept: Vec<usize> = (0..n).filter(|&i| !pred[i]).collect();
    let removed: Vec<usize> = (0..n).filter(|&i| pred[i]).collect();
    write_subset(&ad, &kept, &a.output, &score, &pred)?;
    write_subset(&ad, &removed, &doublets_out, &score, &pred)?;
    if removed.is_empty() {
        eprintln!("cellDoublet-amulet: no doublets predicted; {} is a valid store with zero cells", doublets_out.display());
    }
    Ok(())
}
