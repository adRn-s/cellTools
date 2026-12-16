//! Automatic choice of the number of principal components.
//!
//! * [`elbow`]: maximum distance to the chord of the scree curve (deterministic, no thresholds).
//! * [`jackstraw`]: Seurat-style JackStraw / ScoreJackStraw (permute a random subset of genes,
//!   refit, pool the null loadings per PC, empirical p-value per gene and PC, one-sided KS test
//!   of each PC's gene p-values against Uniform(0,1)).
//! * [`resolve_n_dims`]: the `--n-dims auto-elbow|auto-jackstraw` rule shared by the downstream
//!   commands (cellNeighbors, cellEval, cellWNN) and `--n-pcs auto-*` of cellDoublet.

use anndata::{AnnData, AnnDataOp, ElemCollectionOp};
use anndata_zarr::Zarr;
use anyhow::{anyhow, bail, Context, Result};
use faer::Mat;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

/// Number of PCs before the elbow of the scree curve (the corner PC, where the curve turns flat,
/// is the first one dropped; at least 1).
///
/// The curve is the singular value of each PC (proportional to `sqrt(variance_ratio)`), with PC
/// index and value both rescaled to [0, 1]. The elbow is the point farthest below the chord from
/// the first to the last PC. Ties go to the earlier PC. Fewer than 3 PCs: all of them.
pub fn elbow(var_ratio: &[f64]) -> usize {
    let k = var_ratio.len();
    if k < 3 {
        return k;
    }
    let y: Vec<f64> = var_ratio.iter().map(|&v| v.max(0.0).sqrt()).collect();
    let (hi, lo) = (y[0], y[k - 1]);
    if !(hi > lo) {
        return 1;
    }
    let mut best = (0usize, f64::NEG_INFINITY);
    for (i, &yi) in y.iter().enumerate() {
        let x = i as f64 / (k - 1) as f64;
        let yn = (yi - lo) / (hi - lo);
        let d = (1.0 - x) - yn; // distance to the chord, up to a constant factor
        if d > best.1 + 1e-12 {
            best = (i, d);
        }
    }
    best.0.max(1)
}

/// Number of PCs before the scree curve becomes asymptotic, as read off an elbow plot by eye: the singular values
/// (`sqrt(variance_ratio)`) fall towards a plateau, estimated as the median of the last quarter of the fitted PCs;
/// the cut is the first PC whose height above the plateau is at most `tau` of the first PC's height. At least 1,
/// at most all PCs; a curve with no height above the plateau keeps 1.
pub fn asymptote(var_ratio: &[f64], tau: f64) -> usize {
    let k = var_ratio.len();
    if k < 3 {
        return k;
    }
    let y: Vec<f64> = var_ratio.iter().map(|&v| v.max(0.0).sqrt()).collect();
    let mut tail: Vec<f64> = y[k - k.div_ceil(4)..].to_vec();
    tail.sort_by(|a, b| a.total_cmp(b));
    let floor = tail[tail.len() / 2];
    // A first component that towers over the second (two species, two populations) is not the scale of the rest of the
    // curve: measure the height from the second one, or the tolerance swallows every real component after the first.
    let top = if y[0] > 2.0 * y[1] && y[1] > floor { y[1] } else { y[0] };
    let height = top - floor;
    if !(height > 0.0) {
        return 1;
    }
    y.iter().position(|&v| v - floor <= tau * height).unwrap_or(k).max(1)
}

/// Fewest components an automatic scree rule may keep: a plateau right after a dominant first component (two
/// species, two cell lines) would otherwise leave a one-dimensional space and a degenerate kNN.
pub const MIN_SCREE_PCS: usize = 3;

/// `k` raised to [`MIN_SCREE_PCS`] but never above the `fitted` components.
pub fn with_floor(k: usize, fitted: usize) -> usize {
    k.max(MIN_SCREE_PCS.min(fitted))
}

/// How a `--n-pcs` value that is a number or a scree rule is chosen (LSI of `cellDoublet-atac`).
#[derive(Debug, PartialEq)]
pub enum PcsRule {
    Fixed(usize),
    Elbow,
    Asymptote(f64),
    /// The asymptote choice k, scored again at 2k and 4k (capped at the fitted components); the scores are averaged.
    Ensemble(f64),
}

/// PC counts an ensemble scores: the scree choice `k`, `2k` and `4k`, none above `fitted`, without repeats.
pub fn ensemble_sizes(k: usize, fitted: usize) -> Vec<usize> {
    let mut v: Vec<usize> = [k, 2 * k, 4 * k].iter().map(|&m| m.min(fitted)).collect();
    v.dedup();
    v
}

/// `N`, `auto-elbow`, `auto-asymptote[:TAU]` or `auto-ensemble[:TAU]` (TAU in (0, 1), default 0.1).
pub fn parse_pcs_rule(s: &str) -> Result<PcsRule> {
    match s {
        "auto-elbow" => return Ok(PcsRule::Elbow),
        "auto-asymptote" => return Ok(PcsRule::Asymptote(0.1)),
        "auto-ensemble" => return Ok(PcsRule::Ensemble(0.1)),
        _ => {}
    }
    if let Some(t) = s.strip_prefix("auto-ensemble:") {
        return match t.parse::<f64>() {
            Ok(v) if v > 0.0 && v < 1.0 => Ok(PcsRule::Ensemble(v)),
            _ => Err(anyhow!("'{s}': tau must be in (0, 1)")),
        };
    }
    if let Some(t) = s.strip_prefix("auto-asymptote:") {
        return match t.parse::<f64>() {
            Ok(v) if v > 0.0 && v < 1.0 => Ok(PcsRule::Asymptote(v)),
            _ => Err(anyhow!("'{s}': tau must be in (0, 1)")),
        };
    }
    match s.parse::<usize>() {
        Ok(k) if k >= 1 => Ok(PcsRule::Fixed(k)),
        _ => Err(anyhow!("'{s}' is not a positive number, 'auto-elbow' or 'auto-asymptote[:TAU]'")),
    }
}

/// Per-PC JackStraw result.
pub struct JackStraw {
    /// One-sided KS p-value per PC (small = the PC's genes carry real structure).
    pub p: Vec<f64>,
    /// KS statistic per PC (largest excess of the gene p-value ECDF over Uniform).
    pub d: Vec<f64>,
}

/// Top-`k` loading vectors (genes x k, descending eigenvalue) of the Gram matrix `gram`.
fn top_loadings(gram: &Mat<f64>, k: usize) -> Result<Mat<f64>> {
    let g = gram.nrows();
    let eig = gram.self_adjoint_eigen(faer::Side::Lower).map_err(|e| anyhow!("eigendecomposition failed: {e:?}"))?;
    let u = eig.U();
    let mut out = Mat::<f64>::zeros(g, k);
    for c in 0..k {
        for i in 0..g {
            out[(i, c)] = u[(i, g - 1 - c)];
        }
    }
    Ok(out)
}

/// JackStraw on the scaled matrix `x` (cells x genes), first `k` PCs.
///
/// Each replicate permutes a random `prop` fraction of the gene columns (at least one) across
/// cells and recomputes the PCA loadings; the loadings of the permuted genes are a null sample
/// for every PC. PCs are obtained from the eigendecomposition of the gene Gram matrix X'X, which
/// for a replicate differs from the observed one only in the permuted rows/columns (so a
/// replicate costs one gene-by-gene eigendecomposition, not an SVD of the cell matrix). The
/// observed loadings use the same route. Replicate `r` uses its own RNG seeded from `(seed, r)`,
/// so the result does not depend on scheduling.
pub fn jackstraw(x: &Mat<f32>, k: usize, replicates: usize, prop: f64, seed: u64) -> Result<JackStraw> {
    let (n, g) = (x.nrows(), x.ncols());
    if k == 0 || k > g {
        bail!("jackstraw: k ({k}) must be in 1..={g}");
    }
    if replicates == 0 {
        bail!("jackstraw: need at least 1 replicate");
    }
    if !(prop > 0.0 && prop <= 1.0) {
        bail!("jackstraw: prop must be in (0, 1]");
    }
    let x64 = Mat::<f64>::from_fn(n, g, |i, j| x[(i, j)] as f64);
    let gram = x64.transpose() * &x64;
    let obs = top_loadings(&gram, k)?;
    let m = ((prop * g as f64).round() as usize).clamp(1, g);

    let nulls: Vec<Vec<Vec<f64>>> = (0..replicates)
        .into_par_iter()
        .map(|r| -> Result<Vec<Vec<f64>>> {
            let mut rng = ChaCha8Rng::seed_from_u64(seed ^ (r as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            // partial Fisher-Yates: first m of a permutation of the genes
            let mut genes: Vec<usize> = (0..g).collect();
            for i in 0..m {
                let j = rng.random_range(i..g);
                genes.swap(i, j);
            }
            let sel = &genes[..m];
            let mut xp = Mat::<f64>::zeros(n, m);
            for (jj, &j) in sel.iter().enumerate() {
                let mut col: Vec<f64> = (0..n).map(|i| x64[(i, j)]).collect();
                for i in (1..n).rev() {
                    let t = rng.random_range(0..=i);
                    col.swap(i, t);
                }
                for i in 0..n {
                    xp[(i, jj)] = col[i];
                }
            }
            let mut gm = gram.clone();
            let block = x64.transpose() * &xp; // g x m
            for (jj, &j) in sel.iter().enumerate() {
                for i in 0..g {
                    gm[(i, j)] = block[(i, jj)];
                    gm[(j, i)] = block[(i, jj)];
                }
            }
            let pp = xp.transpose() * &xp; // m x m
            for (ii, &i) in sel.iter().enumerate() {
                for (jj, &j) in sel.iter().enumerate() {
                    gm[(i, j)] = pp[(ii, jj)];
                }
            }
            let v = top_loadings(&gm, k)?;
            Ok((0..k).map(|c| sel.iter().map(|&j| v[(j, c)].abs()).collect()).collect())
        })
        .collect::<Result<Vec<_>>>()?;

    let mut p = Vec::with_capacity(k);
    let mut dstat = Vec::with_capacity(k);
    for c in 0..k {
        let mut null: Vec<f64> = nulls.iter().flat_map(|rep| rep[c].iter().copied()).collect();
        null.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let nn = null.len() as f64;
        let mut gp: Vec<f64> = (0..g)
            .map(|i| {
                let o = obs[(i, c)].abs();
                let ge = null.len() - null.partition_point(|&v| v < o);
                (1.0 + ge as f64) / (1.0 + nn)
            })
            .collect();
        gp.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let gf = g as f64;
        let d = gp.iter().enumerate().map(|(i, &pi)| (i as f64 + 1.0) / gf - pi).fold(0.0f64, f64::max);
        // two-sample one-sided KS: the null ECDF is a finite sample too, so n_eff = g*nn/(g+nn)
        let n_eff = gf * nn / (gf + nn);
        p.push((-2.0 * n_eff * d * d).exp().min(1.0));
        dstat.push(d);
    }
    Ok(JackStraw { p, d: dstat })
}

/// Length of the leading run of PCs with `p < alpha` (Seurat's practice: stop at the first
/// non-significant PC).
pub fn selected_prefix(p: &[f64], alpha: f64) -> usize {
    p.iter().take_while(|&&v| v < alpha).count()
}

/// Write the per-PC table: pc, variance_ratio, cum_variance_ratio, is_elbow, jackstraw_p,
/// jackstraw_stat, selected_jackstraw (`NA` for a method that was not run).
pub fn write_stats_tsv(
    path: &std::path::Path,
    var_ratio: &[f64],
    elbow: Option<usize>,
    js: Option<&JackStraw>,
    n_js: Option<usize>,
) -> Result<()> {
    use std::io::Write;
    let mut f = std::io::BufWriter::new(std::fs::File::create(path).with_context(|| format!("create {}", path.display()))?);
    writeln!(f, "pc\tvariance_ratio\tcum_variance_ratio\tis_elbow\tjackstraw_p\tjackstraw_stat\tselected_jackstraw")?;
    let mut cum = 0.0;
    for (c, &vr) in var_ratio.iter().enumerate() {
        cum += vr;
        let is_e = elbow.map(|e| (c + 1 == e).to_string()).unwrap_or_else(|| "NA".into());
        let (p, d, sel) = match (js, n_js) {
            (Some(j), Some(n)) => (format!("{:.6e}", j.p[c]), format!("{:.6}", j.d[c]), (c < n).to_string()),
            _ => ("NA".into(), "NA".into(), "NA".into()),
        };
        writeln!(f, "{}\t{:.6e}\t{:.6}\t{}\t{}\t{}\t{}", c + 1, vr, cum, is_e, p, d, sel)?;
    }
    Ok(())
}

/// How a `--n-dims` / `--n-pcs` value is to be read.
#[derive(Debug, PartialEq, Eq)]
pub enum DimsSpec {
    Fixed(usize),
    AutoElbow,
    AutoJackstraw,
}

pub fn parse_dims(s: &str) -> Result<DimsSpec> {
    match s {
        "auto-elbow" => Ok(DimsSpec::AutoElbow),
        "auto-jackstraw" => Ok(DimsSpec::AutoJackstraw),
        _ => s
            .parse::<usize>()
            .map(DimsSpec::Fixed)
            .map_err(|_| anyhow!("'{s}' is not a number, 'auto-elbow', 'auto-asymptote' or 'auto-jackstraw'")),
    }
}

/// Number of dimensions of `rep` to use for a downstream command.
///
/// `None` (flag absent) and a number behave as before: all `width` columns, or `min(N, width)`.
/// `auto-elbow` reads `uns/pca_n_pcs_elbow` and otherwise computes the elbow from
/// `uns/pca_variance_ratio`; `auto-jackstraw` needs `uns/pca_n_pcs_jackstraw` (written by
/// `cellRNA --select-pcs jackstraw`). Both are only defined for `X_pca`.
pub fn resolve_n_dims(ad: &AnnData<Zarr>, rep: &str, spec: Option<&str>, width: usize) -> Result<usize> {
    let Some(s) = spec else { return Ok(width) };
    let auto = |what: &str| -> Result<()> {
        if rep != "X_pca" {
            bail!("--n-dims {what} needs --use-rep X_pca (the selection is computed on the PCA), got '{rep}'");
        }
        Ok(())
    };
    if s == "auto-asymptote" {
        auto("auto-asymptote")?;
        let n = match ad.uns().get_item::<u32>("pca_n_pcs_asymptote").ok().flatten() {
            Some(v) => v as usize,
            None => {
                let arr: ndarray::ArrayD<f64> = ad
                    .uns()
                    .get_item::<ndarray::ArrayD<f64>>("pca_variance_ratio")
                    .ok()
                    .flatten()
                    .context("auto-asymptote: neither uns/pca_n_pcs_asymptote nor uns/pca_variance_ratio in the store")?;
                with_floor(asymptote(&arr.iter().copied().collect::<Vec<f64>>(), 0.1), arr.len())
            }
        };
        let n = n.min(width);
        eprintln!("--n-dims {s}: using the first {n} of {width} dimensions of {rep}");
        return Ok(n);
    }
    let n = match parse_dims(s)? {
        DimsSpec::Fixed(n) => return Ok(n.min(width)),
        DimsSpec::AutoElbow => {
            auto("auto-elbow")?;
            match ad.uns().get_item::<u32>("pca_n_pcs_elbow").ok().flatten() {
                Some(v) => v as usize,
                None => {
                    let arr: ndarray::ArrayD<f64> = ad
                        .uns()
                        .get_item::<ndarray::ArrayD<f64>>("pca_variance_ratio")
                        .ok()
                        .flatten()
                        .context("auto-elbow: neither uns/pca_n_pcs_elbow nor uns/pca_variance_ratio in the store")?;
                    elbow(&arr.iter().copied().collect::<Vec<f64>>())
                }
            }
        }
        DimsSpec::AutoJackstraw => {
            auto("auto-jackstraw")?;
            ad.uns().get_item::<u32>("pca_n_pcs_jackstraw").ok().flatten().context(
                "auto-jackstraw: uns/pca_n_pcs_jackstraw not in the store; run cellRNA with --select-pcs jackstraw (or both)",
            )? as usize
        }
    };
    if n == 0 {
        bail!("--n-dims {s}: no PC passed the selection (jackstraw found none significant); give a number instead");
    }
    let n = n.min(width);
    eprintln!("--n-dims {s}: using the first {n} of {width} dimensions of {rep}");
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Singular values 10, 8, 6, 4, 2 then a plateau at 1: variance ratios (unnormalised is fine, only ratios matter).
    fn scree() -> Vec<f64> {
        let mut y = vec![10.0, 8.0, 6.0, 4.0, 2.0];
        y.extend(vec![1.0; 11]);
        y.iter().map(|v: &f64| v * v).collect()
    }

    #[test]
    fn asymptote_stops_where_the_curve_meets_the_plateau() {
        // plateau 1, height 9: tau 0.1 -> first y <= 1.9 is index 5 (the first plateau value): keep 5 PCs
        assert_eq!(asymptote(&scree(), 0.1), 5);
        // a looser tau stops earlier (y <= 1 + 0.5*9 = 5.5 -> index 3)
        assert_eq!(asymptote(&scree(), 0.5), 3);
        // flat curve: nothing above the plateau, keep one; short curves are kept whole
        assert_eq!(asymptote(&vec![1.0; 20], 0.1), 1);
        assert_eq!(asymptote(&[1.0, 0.5], 0.1), 2);
    }

    #[test]
    fn asymptote_ignores_a_dominant_first_component() {
        // one huge component, one real one, then a slowly falling noise plateau (variance ratios of a two-population toy)
        let mut v = vec![0.40, 0.0139];
        v.extend((0..18).map(|i| 0.0091 - 0.0001 * i as f64));
        assert!(asymptote(&v, 0.1) >= 8, "{}", asymptote(&v, 0.1));
        // without a dominant first component the rule is unchanged
        assert_eq!(asymptote(&scree(), 0.1), 5);
    }

    #[test]
    fn ensemble_sizes_double_and_cap() {
        assert_eq!(ensemble_sizes(5, 20), vec![5, 10, 20]);
        assert_eq!(ensemble_sizes(9, 20), vec![9, 18, 20]);
        assert_eq!(ensemble_sizes(15, 20), vec![15, 20]);
        assert_eq!(ensemble_sizes(20, 20), vec![20]);
        assert_eq!(parse_pcs_rule("auto-ensemble").unwrap(), PcsRule::Ensemble(0.1));
        assert_eq!(parse_pcs_rule("auto-ensemble:0.2").unwrap(), PcsRule::Ensemble(0.2));
        assert!(parse_pcs_rule("auto-ensemble:2").is_err());
    }

    #[test]
    fn floor_keeps_a_usable_space() {
        assert_eq!(with_floor(1, 50), 3);
        assert_eq!(with_floor(12, 50), 12);
        assert_eq!(with_floor(1, 2), 2);
    }

    #[test]
    fn pcs_rule_parsing() {
        assert_eq!(parse_pcs_rule("30").unwrap(), PcsRule::Fixed(30));
        assert_eq!(parse_pcs_rule("auto-elbow").unwrap(), PcsRule::Elbow);
        assert_eq!(parse_pcs_rule("auto-asymptote").unwrap(), PcsRule::Asymptote(0.1));
        assert_eq!(parse_pcs_rule("auto-asymptote:0.25").unwrap(), PcsRule::Asymptote(0.25));
        for bad in ["0", "auto", "auto-asymptote:0", "auto-asymptote:1.5", "x"] {
            assert!(parse_pcs_rule(bad).is_err(), "{bad}");
        }
    }
    use crate::rna_core::{pca_fit, scale_columns};
    use rand_distr_free::normal;

    /// Tiny Box-Muller so the tests need no extra dependency.
    mod rand_distr_free {
        use rand::Rng;
        pub fn normal<R: Rng>(rng: &mut R) -> f64 {
            let u: f64 = rng.random_range(1e-12..1.0);
            let v: f64 = rng.random_range(0.0..1.0);
            (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
        }
    }

    /// n x g matrix: `r` latent factors (each gene loads on one factor with weight `amp`) + noise.
    fn synth(n: usize, g: usize, r: usize, amp: f64, seed: u64) -> Mat<f32> {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let lat: Vec<Vec<f64>> = (0..r).map(|_| (0..n).map(|_| normal(&mut rng)).collect()).collect();
        let mut x = Mat::<f32>::zeros(n, g);
        for j in 0..g {
            for i in 0..n {
                let sig = if r > 0 { amp * lat[j % r][i] } else { 0.0 };
                x[(i, j)] = (sig + normal(&mut rng)) as f32;
            }
        }
        scale_columns(&mut x, 10.0);
        x
    }

    #[test]
    fn elbow_on_a_sharp_scree() {
        // 5 large components then a flat tail
        let mut v = vec![0.2, 0.18, 0.16, 0.14, 0.12];
        v.extend(std::iter::repeat(0.002).take(25));
        assert_eq!(elbow(&v), 5);
        assert_eq!(elbow(&[0.5, 0.5]), 2);
        assert_eq!(elbow(&[0.9, 0.05, 0.05]), 1);
        assert_eq!(elbow(&[0.3, 0.3, 0.3, 0.3]), 1);
    }

    #[test]
    fn elbow_recovers_planted_components() {
        for &r in &[3usize, 6, 10] {
            let x = synth(400, 300, r, 1.2, 7 + r as u64);
            let fit = pca_fit(&x, 40);
            let e = elbow(&fit.ratio);
            assert!(e.abs_diff(r) <= 2, "planted {r}, elbow {e}");
        }
    }

    #[test]
    fn jackstraw_recovers_planted_components() {
        for &r in &[3usize, 6] {
            let x = synth(400, 300, r, 1.2, 21 + r as u64);
            let js = jackstraw(&x, 20, 40, 0.05, 1).unwrap();
            let k = selected_prefix(&js.p, 0.05);
            assert!(k.abs_diff(r) <= 1, "planted {r}, jackstraw {k}, p={:?}", js.p);
        }
    }

    #[test]
    fn jackstraw_on_pure_noise_finds_almost_nothing() {
        let x = synth(400, 300, 0, 0.0, 3);
        let js = jackstraw(&x, 20, 40, 0.05, 1).unwrap();
        let k = selected_prefix(&js.p, 0.05);
        assert!(k <= 1, "noise gave {k} significant leading PCs, p={:?}", js.p);
    }

    #[test]
    fn jackstraw_is_deterministic_for_a_seed() {
        let x = synth(200, 120, 4, 1.0, 5);
        let a = jackstraw(&x, 10, 12, 0.05, 9).unwrap();
        let b = jackstraw(&x, 10, 12, 0.05, 9).unwrap();
        let c = jackstraw(&x, 10, 12, 0.05, 10).unwrap();
        assert_eq!(a.p, b.p);
        assert_ne!(a.p, c.p);
    }

    #[test]
    fn dims_spec_parsing() {
        assert_eq!(parse_dims("20").unwrap(), DimsSpec::Fixed(20));
        assert_eq!(parse_dims("auto-elbow").unwrap(), DimsSpec::AutoElbow);
        assert_eq!(parse_dims("auto-jackstraw").unwrap(), DimsSpec::AutoJackstraw);
        assert!(parse_dims("auto").is_err());
        assert!(parse_dims("-3").is_err());
    }
}
