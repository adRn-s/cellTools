# Markers spike: scanpy Wilcoxon against a Rust prototype

Output of `docs/benchmarks/markers_spike.py` (prototype in `markers_spike.rs`, throwaway, not a cellTools
tool). Context and decisions: `docs/cellstudio/markers_design.md`.

Input: the martzloff mouse sample (`SCF-GFP_mouse_digest_cells`, `qc.mt_prefix='mt-'`) after a real
qc, features, graph, cluster chain at cluster resolution 0.4. The matrix is `X` of `05_cluster.zarr`
(log1p of counts per 10k), all 20,300 genes kept by the chain, one-vs-rest for each cluster. Both engines
read the same dumped matrix and labels. scanpy 1.12.4, numpy 2.5.4, scipy 1.18.1, Python 3.14.

Read the timings as a rough order of magnitude: the host (deep19) was shared and heavily loaded the whole
time (load average in the first line below, far above the core count), scanpy was run once and the
Rust prototype is the best of 3. The chain itself ran in 1 to 10 s per stage except UMAP (about 50 s); it is
not part of the comparison. Scaling with more cells was not measured.

Summary:

- Rust, with the scanpy formula, reproduces scanpy's `rank_genes_groups(method="wilcoxon")` to single
  precision (z to 4e-6, p to a relative 5e-7, identical top 50 in all 13 clusters).
- scanpy's default has no tie correction. About 87% of the values of a gene are the same zero here, so
  tie correction is not minor: the tie-corrected test (R `wilcox.test`, which Seurat's Wilcoxon follows; not checked against Seurat itself here) shares on average
  only 22.8 of 50 top genes per cluster with scanpy's default (minimum 4). scanpy with `tie_correct=True`
  gives the same top 50 and the same ranking as the Rust tie-corrected z in every cluster.
- Runtime: 2.3 s wall (8 threads, TSV write included) against 76 s, memory 250 MB against 645 MB.
- The Seurat log fold change (log of the mean of `expm1`) and scanpy's (`expm1` of the mean of the
  log values) are different quantities: Spearman 0.61 over all pairs, median absolute difference 0.87 log2.

---

cells 6980, genes 20300, clusters 13 at resolution 0.4, cluster sizes {'0': 1616, '1': 1582, '2': 1088, '3': 701, '4': 453, '5': 433, '6': 414, '7': 306, '8': 143, '9': 95, '10': 82, '11': 55, '12': 12}, threads 8

## Runtime and peak memory (wall s, peak RSS MB; includes process start and data load)

Load average of the host while this ran: 327 on 128 cores. scanpy: one run (inner s = rank_genes_groups only, on a loaded matrix); Rust: best of 3, inner s = load / CSR to CSC / compute / TSV write.

| run | threads | wall s | peak RSS MB | inner s |
|---|---|---|---|---|
| scanpy wilcoxon one-vs-rest | 8 | 76.23 | 644.92 | 51.05 |
| scanpy wilcoxon one-vs-rest, tie_correct | 8 | 94.03 | 642.30 | 72.00 |
| scanpy wilcoxon one-vs-rest | 1 | 64.24 | 642.52 | 39.57 |
| scanpy wilcoxon 0 vs 1 | 8 | 33.49 | 608.58 | 24.97 |
| Rust prototype one-vs-rest | 8 | 2.27 | 247.77 | 0.31 / 0.43 / 0.45 / 1.04 |
| Rust prototype one-vs-rest | 1 | 4.30 | 248.89 | 0.16 / 0.30 / 3.25 / 0.58 |
| Rust prototype 0 vs 1 | 8 | 1.63 | 248.93 | 0.30 / 0.63 / 0.38 / 0.25 |

## Agreement of the top 50 genes per cluster (ranked by score, positive side)

| comparison | mean top-50 overlap | min overlap | mean rho (shared genes) | min rho (all genes) |
|---|---|---|---|---|
| Rust z (scanpy formula) vs scanpy default | 50 | 50 | 1 | 1 |
| Rust z (ties + continuity, R) vs scanpy tie_correct | 50 | 50 | 1 | 1 |
| Rust z (ties + continuity, R) vs scanpy default | 22.77 | 4 | 0.3344 | 0.8989 |

Per cluster, Rust (scanpy formula) vs scanpy default:

| cluster | overlap | rho_top | rho_all |
|---|---|---|---|
| 0 | 50 | 1.0000 | 1.0000 |
| 1 | 50 | 1.0000 | 1.0000 |
| 2 | 50 | 1.0000 | 1.0000 |
| 3 | 50 | 1.0000 | 1.0000 |
| 4 | 50 | 1.0000 | 1.0000 |
| 5 | 50 | 1.0000 | 1.0000 |
| 6 | 50 | 1.0000 | 1.0000 |
| 7 | 50 | 1.0000 | 1.0000 |
| 8 | 50 | 1.0000 | 1.0000 |
| 9 | 50 | 1.0000 | 1.0000 |
| 10 | 50 | 1.0000 | 1.0000 |
| 11 | 50 | 1.0000 | 1.0000 |
| 12 | 50 | 1.0000 | 1.0000 |

## Numerical agreement over all (cluster, gene) pairs

- |z_rust - z_scanpy| max 4.00e-06; p-value max relative difference 4.96e-07 (over p > 1e-300)
- Seurat-style log2FC (mean of expm1, then log2(mean+1)) vs scanpy log2FC: Spearman 0.6138, median |diff| 0.868, scanpy-formula in Rust vs scanpy max |diff| 2.00e-06
- pct detected, Rust vs scanpy pts: max |diff| 5.00e-07

## Tie handling

- scipy `mannwhitneyu(use_continuity=True, method='asymptotic')` (tie-corrected variance) vs Rust z_r, 300 random (cluster, gene) pairs (289 with p > 1e-250): max |z| difference 6.34e-05
- share of the zero block: mean fraction of cells with a zero per gene 0.870
- z with ties+continuity vs scanpy z: median |z_r| / |z_scanpy| = 2.957, 5th and 95th percentile 1.042 and 24.105

## Normal approximation and p-value correction

- smallest group 12 cells (rest 6968). Ties (about 87% of the values of a gene are the same zero) rule out exact p-values, so the normal approximation is the only option; with a group of 12 cells it is rough, and p-values of such a cluster are best read as a ranking
- p underflow (p = 0 in double precision, |z| > 38.5): scanpy formula 30, tie-corrected 561 of 263900 (cluster, gene) pairs; ranking by z, not by p, keeps their order
- genes passing, per cluster. BH: Benjamini-Hochberg over all genes of the cluster (scanpy default). Bonferroni: p times the number of genes of the object (Seurat). Seurat set: the tie-corrected Bonferroni p < 0.05, max(pct1, pct2) >= 0.05 (min.pct), avg_log2FC > 0.25 (logfc.threshold, only.pos), Seurat log2FC

| cluster | BH q<0.05 (scanpy z) | BH q<0.05 (tie-corrected z) | Bonferroni p<0.05 (tie-corrected z) | Seurat set |
|---|---|---|---|---|
| 0 | 3862 | 7613 | 3572 | 477 |
| 1 | 3338 | 7426 | 3246 | 487 |
| 10 | 1792 | 3804 | 693 | 116 |
| 11 | 1009 | 2242 | 834 | 349 |
| 12 | 191 | 2051 | 759 | 414 |
| 2 | 3485 | 6988 | 3011 | 470 |
| 3 | 3509 | 7611 | 3039 | 575 |
| 4 | 4182 | 7632 | 3952 | 1375 |
| 5 | 6130 | 10556 | 5135 | 43 |
| 6 | 4336 | 8196 | 3759 | 682 |
| 7 | 4638 | 8933 | 3294 | 333 |
| 8 | 9037 | 13228 | 9908 | 1588 |
| 9 | 8510 | 13318 | 9534 | 1573 |

## Contrast 0 vs 1 (only those two cells sets)

- top-50 overlap with scanpy (groups=[0], reference=1): 50, rho 1.0000; max |z diff| 3.00e-06

