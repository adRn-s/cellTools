# HVG methods on brain10k

Store: 10x GEM-X Human Brain 10k multiome (RNA part), `scRNA-rs -p 8`, 2000 HVGs unless noted.
Everything below uses the same QC, normalization and PCA (50 PCs); only `--hvg-*` / `--pca-input`
change. Reference is the default run (`loess_variance`, equal to `--hvg-preset seurat_v3`).
Numbers from `compare_hvg_methods.py`: Jaccard of the selected gene sets, mean cosine of the first
10 principal angles between the PC subspaces, and Leiden (scanpy, k=15 neighbours on `X_pca`,
resolution 1, seed 0) ARI against the default clustering. One run each, no repeats.

| run | flags | Jaccard vs default | PC subspace cos (10 PCs) | Leiden ARI vs default | clusters |
|---|---|---|---|---|---|
| default | none | 1.000 | 1.000 | 1.000 | 30 |
| seurat | `--hvg-preset seurat` | 0.248 | 0.791 | 0.406 | 29 |
| cell_ranger | `--hvg-preset cell_ranger` | 0.351 | 0.809 | 0.427 | 34 |
| pearson_residuals | `--hvg-preset pearson_residuals` | 0.305 | 0.758 | 0.394 | 31 |
| seurat, cutoffs | `--hvg-preset seurat --hvg-min-disp 0.5` | 0.214 | 0.809 | 0.369 | 28 (6023 HVGs) |
| seurat, cutoffs, capped | `... --hvg-max-genes 2000` | 0.295 | 0.799 | 0.437 | 28 |
| PCA on residuals | `--pca-input pearson_residuals` (default HVGs) | 1.000 | 0.610 | 0.315 | 42 |
| residual HVGs + residual PCA | `--hvg-preset pearson_residuals --pca-input pearson_residuals` | 0.305 | 0.846 | 0.334 | 33 |

Pairwise Jaccard between methods ranges 0.21 to 0.48 (`cell_ranger` and `pearson_residuals` are
closest at 0.48). The wall time of every 2000-gene run was 14 to 16 s; the uncapped cutoff run
selected 6023 genes and took 73 s (thin SVD of a cells x HVG matrix).

These numbers describe how different the choices are, not which one is best: there is no ground
truth in this table. The `loess_variance` implementation differs from scanpy/skmisc by up to 1.3 %
in `variances_norm` on a 299-gene matrix (same selected set) and by 1.7e-4 in log10 variance on the
32,847 genes of brain10k (the kd-tree cell layout of skmisc's loess is not a plain median split and
is not reproduced exactly).
