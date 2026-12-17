//! Clustering agreement and embedding quality metrics.
//!
//! `ari` and `nmi` (arithmetic-mean normalization, matching sklearn's default) and
//! `silhouette` are implemented here.

use rayon::prelude::*;
use nalgebra_sparse::csr::CsrMatrix;
use std::collections::{HashMap, BTreeMap};

/// Contingency counts of two label vectors: `((a_label, b_label) -> n, a sizes, b sizes)`.
/// Panics when lengths differ.
fn contingency(a: &[usize], b: &[usize]) -> (HashMap<(usize, usize), f64>, HashMap<usize, f64>, HashMap<usize, f64>) {
    assert_eq!(a.len(), b.len(), "partitions differ in length");
    let mut joint: HashMap<(usize, usize), f64> = HashMap::new();
    let mut sa: HashMap<usize, f64> = HashMap::new();
    let mut sb: HashMap<usize, f64> = HashMap::new();
    for (&x, &y) in a.iter().zip(b) {
        *joint.entry((x, y)).or_default() += 1.0;
        *sa.entry(x).or_default() += 1.0;
        *sb.entry(y).or_default() += 1.0;
    }
    (joint, sa, sb)
}

/// Adjusted Rand index. 1.0 for identical partitions (also for empty input or a single
/// cluster on both sides), ~0 for independent ones.
pub fn ari(truth: &[usize], pred: &[usize]) -> f64 {
    let n = truth.len() as f64;
    let (joint, sa, sb) = contingency(truth, pred);
    let comb2 = |x: f64| x * (x - 1.0) / 2.0;
    let sum_n: f64 = joint.values().map(|&v| comb2(v)).sum();
    let sum_a: f64 = sa.values().map(|&v| comb2(v)).sum();
    let sum_b: f64 = sb.values().map(|&v| comb2(v)).sum();
    let total = comb2(n);
    if total == 0.0 {
        return 1.0;
    }
    let expected = sum_a * sum_b / total;
    let max_val = (sum_a + sum_b) / 2.0;
    if (max_val - expected).abs() < 1e-10 {
        return 1.0;
    }
    (sum_n - expected) / (max_val - expected)
}

/// Normalized mutual information, natural log, arithmetic-mean normalization (sklearn
/// default). 1.0 for identical partitions or when both sides have zero entropy.
pub fn nmi(truth: &[usize], pred: &[usize]) -> f64 {
    let n = truth.len() as f64;
    if truth.is_empty() {
        return 1.0;
    }
    let (joint, sa, sb) = contingency(truth, pred);
    let entropy = |s: &HashMap<usize, f64>| -> f64 { -s.values().map(|&c| (c / n) * (c / n).ln()).sum::<f64>() };
    let (ha, hb) = (entropy(&sa), entropy(&sb));
    let mi: f64 = joint
        .iter()
        .map(|(&(x, y), &c)| (c / n) * ((c * n) / (sa[&x] * sb[&y])).ln())
        .sum();
    let denom = (ha + hb) / 2.0;
    if denom <= 0.0 {
        return 1.0;
    }
    mi / denom
}

/// Exact euclidean silhouette. `x` is row-major n×d; `labels` are cluster ids.
/// Cells in singleton clusters get silhouette 0 (sklearn convention).
/// Returns (mean, per-cell values).
pub fn silhouette(x: &[f32], n: usize, d: usize, labels: &[u32]) -> (f64, Vec<f64>) {
    assert_eq!(x.len(), n * d);
    assert_eq!(labels.len(), n);
    let mut members: BTreeMap<u32, Vec<usize>> = Default::default();
    for (i, &l) in labels.iter().enumerate() {
        members.entry(l).or_default().push(i);
    }
    let dist = |a: usize, b: usize| -> f64 {
        let (ra, rb) = (&x[a * d..(a + 1) * d], &x[b * d..(b + 1) * d]);
        ra.iter()
            .zip(rb)
            .map(|(p, q)| {
                let t = (p - q) as f64;
                t * t
            })
            .sum::<f64>()
            .sqrt()
    };
    let per: Vec<f64> = (0..n)
        .into_par_iter()
        .map(|i| {
            let own = labels[i];
            let own_members = &members[&own];
            if own_members.len() <= 1 {
                return 0.0;
            }
            let a = own_members.iter().filter(|&&j| j != i).map(|&j| dist(i, j)).sum::<f64>()
                / (own_members.len() - 1) as f64;
            let b = members
                .iter()
                .filter(|(l, _)| **l != own)
                .map(|(_, mem)| mem.iter().map(|&j| dist(i, j)).sum::<f64>() / mem.len() as f64)
                .fold(f64::INFINITY, f64::min);
            if !b.is_finite() {
                return 0.0;
            }
            (b - a) / a.max(b)
        })
        .collect();
    let mean = per.iter().sum::<f64>() / n.max(1) as f64;
    (mean, per)
}

/// Newman-Girvan modularity using adjacency weights.
pub fn modularity(adj: &CsrMatrix<f32>, labels: &[u32]) -> f64 {
    let n = adj.nrows();
    if n == 0 || labels.len() != n {
        return 0.0;
    }
    let mut total_weight = 0.0;
    let mut degrees = vec![0.0; n];
    for (i, row) in adj.row_iter().enumerate() {
        let deg: f32 = row.values().iter().sum();
        degrees[i] = deg as f64;
        total_weight += deg as f64;
    }
    if total_weight <= 0.0 {
        return 0.0;
    }
    let two_m = total_weight;
    // Newman Q = sum_ij A_ij d(c_i,c_j) / 2m - sum_c (deg_c / 2m)^2
    // The first term sums stored intra-community entries; the null-model term is
    // per community, so non-adjacent pairs are covered by the second term.
    let max_label = labels.iter().filter(|&&l| l != u32::MAX).map(|&l| l as usize).max().unwrap_or(0);
    let mut comm_deg = vec![0.0f64; max_label + 1];
    for (i, &l) in labels.iter().enumerate() {
        if l != u32::MAX {
            comm_deg[l as usize] += degrees[i];
        }
    }
    let mut intra = 0.0;
    for (i, row) in adj.row_iter().enumerate() {
        let li = labels[i];
        if li == u32::MAX {
            continue;
        }
        for (&j, &w) in row.col_indices().iter().zip(row.values()) {
            if labels[j] == li {
                intra += w as f64;
            }
        }
    }
    let null: f64 = comm_deg.iter().map(|&d| (d / two_m) * (d / two_m)).sum();
    intra / two_m - null
}

/// Davies-Bouldin index for embedding and labels.
pub fn davies_bouldin(x: &[f32], n: usize, d: usize, labels: &[u32]) -> f64 {
    assert_eq!(x.len(), n * d);
    assert_eq!(labels.len(), n);
    let mut members: BTreeMap<u32, Vec<usize>> = Default::default();
    for (i, &l) in labels.iter().enumerate() {
        if l != u32::MAX {
            members.entry(l).or_default().push(i);
        }
    }
    let k = members.len();
    if k <= 1 {
        return 0.0;
    }

    let mut centroids: BTreeMap<u32, Vec<f64>> = Default::default();
    let mut dispersions: BTreeMap<u32, f64> = Default::default();

    for (&l, indices) in &members {
        let mut centroid = vec![0.0; d];
        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            for (c_val, &val) in centroid.iter_mut().zip(row) {
                *c_val += val as f64;
            }
        }
        let count = indices.len() as f64;
        for c_val in &mut centroid {
            *c_val /= count;
        }

        let mut disp = 0.0;
        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            let dist_sq = row.iter()
                .zip(&centroid)
                .map(|(p, c)| {
                    let t = *p as f64 - c;
                    t * t
                })
                .sum::<f64>();
            disp += dist_sq.sqrt();
        }
        disp /= count;

        centroids.insert(l, centroid);
        dispersions.insert(l, disp);
    }

    let labels_vec: Vec<u32> = members.keys().cloned().collect();
    let mut db_sum = 0.0;

    for &l_i in &labels_vec {
        let c_i = &centroids[&l_i];
        let s_i = dispersions[&l_i];
        let mut max_r = 0.0;
        for &l_j in &labels_vec {
            if l_i == l_j {
                continue;
            }
            let c_j = &centroids[&l_j];
            let s_j = dispersions[&l_j];
            let dist_c = c_i.iter()
                .zip(c_j)
                .map(|(p, q)| {
                    let t = p - q;
                    t * t
                })
                .sum::<f64>()
                .sqrt();
            let r_ij = if dist_c > 0.0 { (s_i + s_j) / dist_c } else { 0.0 };
            if r_ij > max_r {
                max_r = r_ij;
            }
        }
        db_sum += max_r;
    }

    db_sum / k as f64
}

/// Calinski-Harabasz index (Variance Ratio Criterion).
pub fn calinski_harabasz(x: &[f32], n: usize, d: usize, labels: &[u32]) -> f64 {
    assert_eq!(x.len(), n * d);
    assert_eq!(labels.len(), n);
    let mut members: BTreeMap<u32, Vec<usize>> = Default::default();
    for (i, &l) in labels.iter().enumerate() {
        if l != u32::MAX {
            members.entry(l).or_default().push(i);
        }
    }
    let k = members.len();
    let valid_n = members.values().map(|v| v.len()).sum::<usize>();
    if k <= 1 || valid_n <= k {
        return 0.0;
    }

    let mut global_centroid = vec![0.0; d];
    for (_, indices) in &members {
        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            for (c_val, &val) in global_centroid.iter_mut().zip(row) {
                *c_val += val as f64;
            }
        }
    }
    let n_f = valid_n as f64;
    for c_val in &mut global_centroid {
        *c_val /= n_f;
    }

    let mut ss_b = 0.0;
    let mut ss_w = 0.0;

    for (_, indices) in &members {
        let mut centroid = vec![0.0; d];
        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            for (c_val, &val) in centroid.iter_mut().zip(row) {
                *c_val += val as f64;
            }
        }
        let cluster_n = indices.len() as f64;
        for c_val in &mut centroid {
            *c_val /= cluster_n;
        }

        let dist_to_global = centroid.iter()
            .zip(&global_centroid)
            .map(|(p, q)| {
                let t = p - q;
                t * t
            })
            .sum::<f64>();
        ss_b += cluster_n * dist_to_global;

        for &idx in indices {
            let row = &x[idx * d..(idx + 1) * d];
            let dist_to_centroid = row.iter()
                .zip(&centroid)
                .map(|(p, c)| {
                    let t = *p as f64 - c;
                    t * t
                })
                .sum::<f64>();
            ss_w += dist_to_centroid;
        }
    }

    if ss_w == 0.0 {
        return 0.0;
    }

    (ss_b / (k as f64 - 1.0)) / (ss_w / (n_f - k as f64))
}

/// Cluster sizes mapping.
pub fn cluster_sizes(labels: &[u32]) -> HashMap<u32, usize> {
    let mut sizes = HashMap::new();
    for &l in labels {
        *sizes.entry(l).or_default() += 1;
    }
    sizes
}
/// Median of `xs` (copy, sorted; NaN skipped). Empty input -> NaN.
pub fn median(xs: &[f64]) -> f64 {
    let mut v: Vec<f64> = xs.iter().copied().filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.total_cmp(b));
    let m = v.len() / 2;
    if v.len() % 2 == 1 { v[m] } else { 0.5 * (v[m - 1] + v[m]) }
}

/// MAD-based lower outlier bound on `xs`: `median - k * 1.4826 * MAD`.
/// Returns NaN for empty input. Applied to already-transformed values
/// (caller does log1p). Zero MAD (no spread) returns the minimum so that
/// no cell is excluded by float rounding.
pub fn mad_lower_bound(xs: &[f64], k: f64) -> f64 {
    let med = median(xs);
    if !med.is_finite() {
        return f64::NAN;
    }
    let mad = median(&xs.iter().map(|x| (x - med).abs()).collect::<Vec<_>>());
    if mad == 0.0 {
        // No spread in the middle half: the median itself is the inlier level.
        // Callers nudge the bound down by a relative epsilon to survive the
        // log1p/exp_m1 round-trip at a >= gate.
        return med;
    }
    med - k * 1.4826 * mad
}

/// MAD-based upper outlier bound on `xs`: `median + k * 1.4826 * MAD` (mirror of `mad_lower_bound`; a zero MAD
/// returns the median, so only values above it are excluded). NaN for empty input.
pub fn mad_upper_bound(xs: &[f64], k: f64) -> f64 {
    let med = median(xs);
    if !med.is_finite() {
        return f64::NAN;
    }
    let mad = median(&xs.iter().map(|x| (x - med).abs()).collect::<Vec<_>>());
    if mad == 0.0 {
        return med;
    }
    med + k * 1.4826 * mad
}

/// Upper bound, in log1p space, of a `--max-*` gate given as a number or `"auto"` (MAD upper bound, k = 3);
/// the counterpart of `gate_log_threshold`.
pub fn gate_log_upper_threshold(arg: &str, flag: &str, log_values: &[f64], tool: &str, metric: &str, decimals: usize) -> anyhow::Result<f64> {
    use anyhow::Context;
    if arg == "auto" {
        let t = mad_upper_bound(log_values, 3.0);
        let name = flag.trim_start_matches('-').replace('-', "_");
        eprintln!("{tool}: auto {name} = {:.*} (MAD upper bound on log1p {metric})", decimals, t.exp_m1().max(0.0));
        Ok(t)
    } else {
        Ok(arg.parse::<f64>().with_context(|| format!("invalid {flag} '{arg}' (number or 'auto')"))?.max(0.0).ln_1p())
    }
}

/// Lower bound, in log1p space, of a `--min-*` gate given as a number or `"auto"` (MAD lower bound, k = 3).
/// `log_values` are the log1p metric values of the cells the gate applies to, `flag` is the option name
/// (e.g. `--min-genes`, shown in the error), `metric` names the metric in the stderr line that reports an
/// `auto` choice (`{tool}: auto min_genes = 123.4 (...)`), with `decimals` digits. Shared by cellQC-rna and cellQC-atac.
pub fn gate_log_threshold(arg: &str, flag: &str, log_values: &[f64], tool: &str, metric: &str, decimals: usize) -> anyhow::Result<f64> {
    use anyhow::Context;
    if arg == "auto" {
        let t = mad_lower_bound(log_values, 3.0);
        let name = flag.trim_start_matches('-').replace('-', "_");
        eprintln!("{tool}: auto {name} = {:.*} (MAD lower bound on log1p {metric})", decimals, t.exp_m1().max(0.0));
        Ok(t)
    } else {
        Ok(arg.parse::<f64>().with_context(|| format!("invalid {flag} '{arg}' (number or 'auto')"))?.max(0.0).ln_1p())
    }
}

/// Cell/empty-droplet cutoff from the barcode-rank curve (the knee of DropletUtils' `barcodeRanks`): on the log-log
/// plot of count against rank, take the steepest drop over a 0.05-decade (12%) rank window, scanning from rank
/// `min(100, barcodes / 10)`, and return the count where that window starts, with the number of barcodes at or
/// above it. The window start keeps the cutoff on the cell side of the drop (precise, loses the smallest cells).
/// NaN and 0 when there is no drop (flat curve, or fewer than two barcodes with a positive count). Needs the
/// empty droplets in `counts`; on an already filtered matrix it finds the steepest part of the tail and removes
/// real small cells.
pub fn knee_cutoff(counts: &[f64]) -> (f64, usize) {
    let mut v: Vec<f64> = counts.iter().copied().filter(|x| x.is_finite() && *x > 0.0).collect();
    v.sort_by(|a, b| b.total_cmp(a));
    let n = v.len();
    if n < 2 {
        return (f64::NAN, 0);
    }
    let step = 0.05f64;
    let (mut e, end) = ((n as f64 / 10.0).clamp(1.0, 100.0).log10(), (n as f64).log10());
    let (mut best_slope, mut best_rank) = (0.0, 0usize);
    while e < end {
        let r = 10f64.powf(e).round() as usize;
        let r2 = 10f64.powf(e + step).round() as usize;
        e += 0.01;
        if r2 > n || r2 <= r {
            continue;
        }
        let slope = (v[r2 - 1].log10() - v[r - 1].log10()) / (r2 as f64 / r as f64).log10();
        if slope < best_slope {
            (best_slope, best_rank) = (slope, r);
        }
    }
    if best_rank == 0 {
        return (f64::NAN, 0);
    }
    let cutoff = v[best_rank - 1];
    (cutoff, v.partition_point(|&x| x >= cutoff))
}

/// `gate_log_threshold` for a gate on a per-barcode count that also takes `"droplet"`: the barcode-rank knee
/// (`knee_cutoff`), which separates cells from empty droplets when the input holds every barcode.
pub fn gate_log_count_threshold(arg: &str, flag: &str, log_values: &[f64], tool: &str, metric: &str, decimals: usize) -> anyhow::Result<f64> {
    if arg != "droplet" {
        return gate_log_threshold(arg, flag, log_values, tool, metric, decimals);
    }
    let counts: Vec<f64> = log_values.iter().map(|x| x.exp_m1().round()).collect();
    let (cutoff, n_cells) = knee_cutoff(&counts);
    if !cutoff.is_finite() {
        anyhow::bail!("{flag} droplet: no drop in the barcode-rank curve of {metric}");
    }
    let name = flag.trim_start_matches('-').replace('-', "_");
    eprintln!("{tool}: droplet {name} = {:.*} (barcode-rank knee on {metric}: {n_cells} of {} barcodes at or above)", decimals, cutoff, log_values.len());
    Ok(cutoff.ln_1p())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn knee_separates_cells_from_empty_droplets() {
        // 500 cells with 4000..6000 counts, 20000 empty droplets with 1..=30 counts
        let mut c: Vec<f64> = (0..500).map(|i| 4000.0 + (i * 4) as f64).collect();
        c.extend((0..20000).map(|i| 1.0 + (i % 30) as f64));
        let (cut, n) = knee_cutoff(&c);
        assert!(cut >= 4000.0 && (400..=500).contains(&n), "cutoff {cut}, {n} cells");
        assert!(knee_cutoff(&[0.0, f64::NAN]).0.is_nan());
        assert!(knee_cutoff(&[7.0; 50]).0.is_nan(), "flat curve has no knee");
    }

    #[test]
    fn droplet_gate_is_a_plain_threshold_in_log_space() {
        let mut c: Vec<f64> = (0..500).map(|i| 4000.0 + (i * 4) as f64).collect();
        c.extend((0..20000).map(|i| 1.0 + (i % 30) as f64));
        let lv: Vec<f64> = c.iter().map(|x| x.ln_1p()).collect();
        let t = gate_log_count_threshold("droplet", "--min-counts", &lv, "t", "total_counts", 1).unwrap();
        let (cut, n) = knee_cutoff(&c);
        assert_eq!(lv.iter().filter(|&&x| x >= t).count(), n);
        assert!((t - cut.ln_1p()).abs() < 1e-12);
        // other values behave as in gate_log_threshold
        assert_eq!(gate_log_count_threshold("50", "--min-counts", &lv, "t", "total_counts", 1).unwrap(), 50f64.ln_1p());
        assert!(gate_log_count_threshold("x", "--min-counts", &lv, "t", "total_counts", 1).is_err());
        assert!(gate_log_count_threshold("droplet", "--min-counts", &[3f64.ln_1p(); 20], "t", "total_counts", 1).is_err());
    }

    #[test]
    fn test_silhouette_basic() {
        let x = vec![0.0, 0.0, 1.0, 1.0, 10.0, 10.0, 11.0, 11.0];
        let labels = vec![0, 0, 1, 1];
        let (mean, _) = silhouette(&x, 4, 2, &labels);
        assert!(mean > 0.0);
    }

    #[test]
    fn ari_nmi_match_sklearn_reference() {
        // sklearn: adjusted_rand_score([0,0,1,1],[0,0,1,2]) = 0.5714285714285714
        //          normalized_mutual_info_score([0,0,1,1],[0,0,1,2]) = 0.8
        let (t, p) = ([0usize, 0, 1, 1], [0usize, 0, 1, 2]);
        assert!((ari(&t, &p) - 0.5714285714285714).abs() < 1e-12);
        assert!((nmi(&t, &p) - 0.8).abs() < 1e-12);
        // label names are irrelevant; identical partitions score 1
        assert!((ari(&[5, 5, 9, 9], &[0, 0, 1, 1]) - 1.0).abs() < 1e-12);
        assert!((nmi(&[5, 5, 9, 9], &[0, 0, 1, 1]) - 1.0).abs() < 1e-12);
        // independent partitions: sklearn ARI = -0.5
        assert!((ari(&[0, 0, 1, 1], &[0, 1, 0, 1]) + 0.5).abs() < 1e-12);
    }

    /// Symmetric unweighted CSR from undirected edge list (both directions stored).
    fn undirected_csr(n: usize, edges: &[(usize, usize)]) -> CsrMatrix<f32> {
        let mut rows: Vec<Vec<usize>> = vec![Vec::new(); n];
        for &(a, b) in edges {
            rows[a].push(b);
            rows[b].push(a);
        }
        let mut offsets = vec![0usize];
        let mut cols = Vec::new();
        for r in rows.iter_mut() {
            r.sort_unstable();
            cols.extend_from_slice(r);
            offsets.push(cols.len());
        }
        let vals = vec![1.0f32; cols.len()];
        CsrMatrix::try_from_csr_data(n, n, offsets, cols, vals).unwrap()
    }

    #[test]
    fn modularity_two_disjoint_cliques_is_half() {
        // two disjoint K10 communities: Q = 2*(45/90 - (90/180)^2) = 0.5
        let mut edges = Vec::new();
        for base in [0usize, 10] {
            for a in 0..10 {
                for b in (a + 1)..10 {
                    edges.push((base + a, base + b));
                }
            }
        }
        let adj = undirected_csr(20, &edges);
        let labels: Vec<u32> = (0..20).map(|i| (i / 10) as u32).collect();
        assert!((modularity(&adj, &labels) - 0.5).abs() < 1e-12);
        // one community holding everything: Q = 0
        let one = vec![0u32; 20];
        assert!(modularity(&adj, &one).abs() < 1e-12);
    }
    #[test]
    fn median_skips_nan_and_sorts() {
        assert_eq!(median(&[3.0, f64::NAN, 1.0, 2.0]), 2.0);
        assert_eq!(median(&[4.0, 1.0, 3.0, 2.0]), 2.5);
        assert!(median(&[]).is_nan());
        assert!(median(&[f64::NAN]).is_nan());
    }

    #[test]
    fn mad_bounds_on_symmetric_sample() {
        // 1..=19: median 10, MAD 5 -> lower bound 10 - k*1.4826*5
        let xs: Vec<f64> = (1..=19).map(|i| i as f64).collect();
        assert!((mad_lower_bound(&xs, 3.0) - (10.0 - 3.0 * 1.4826 * 5.0)).abs() < 1e-12);
        // zero MAD (constant input): bound = median -> only cells below it are excluded
        let c = vec![7.0; 10];
        assert_eq!(mad_lower_bound(&c, 3.0), 7.0);
    }

    #[test]
    fn mad_upper_bound_mirrors_the_lower_one() {
        let xs: Vec<f64> = (1..=19).map(|i| i as f64).collect();
        assert!((mad_upper_bound(&xs, 3.0) - (10.0 + 3.0 * 1.4826 * 5.0)).abs() < 1e-12);
        assert_eq!(mad_upper_bound(&vec![7.0; 10], 3.0), 7.0);
        assert!(mad_upper_bound(&[], 3.0).is_nan());
    }
}
