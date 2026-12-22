# cellRNA: number of PCs and highly variable genes

This note covers `cellRNA --select-pcs`, `--n-dims auto-asymptote`, `--n-hvg` and the HVG methods.

## Number of PCs

`cellRNA` always stores `--n-pcs` PCs (default 50) in `X_pca`. `--select-pcs` (default `none`) only
suggests how many of them to use downstream:

- `asymptote`: the first PC within 0.1 of the scree plateau, at least 3. Stored in
  `uns/pca_n_pcs_asymptote`. Use it with `--n-dims auto-asymptote` in `cellNeighbors`, `cellWNN` and
  `cellEval` (in cellStudio: `features.use_pcs = auto-asymptote`).
- `elbow` (the knee of the singular-value curve) and `jackstraw` (Seurat's test; it kept all 50 PCs on
  brain10k) are also available.

Default: use all 50 PCs. The asymptote is available but is not the default.

Leiden clusters (k = 15, resolution 1) against cell-type labels, 2000 HVGs:

| Dataset (cells) | 50 PCs ARI / NMI | Asymptote PCs | Asymptote ARI / NMI | Elbow PCs | Elbow ARI / NMI |
|---|---|---|---|---|---|
| SHARE-seq brain (3998) | 0.668 / 0.762 | 20 | 0.654 / 0.747 | 16 | 0.541 / 0.702 |
| brain10k (10045) | 0.252 / 0.502 | 11 | 0.221 / 0.499 | 6 | 0.152 / 0.471 |
| BMMC, 20000 of 69249 | 0.504 / 0.715 | 16 | 0.451 / 0.700 | 12 | 0.448 / 0.683 |

The asymptote lands at 11-20 PCs everywhere and agrees with the labels equal or slightly worse than 50
PCs (ARI -0.014, -0.031, -0.053). The elbow is too aggressive. The best fixed count differs per dataset
(ARI at 10 / 20 / 30 / 50 PCs: SHARE-seq brain 0.437 / 0.654 / 0.698 / 0.668, brain10k 0.214 / 0.287 /
0.260 / 0.252, BMMC 0.374 / 0.444 / 0.457 / 0.504). The selection itself costs a few milliseconds, and
`cellNeighbors` runs 2-3x faster with 11-20 PCs than with 50.

When to change: use `auto-asymptote` when you want a smaller, reproducible embedding and accept a small
loss in agreement with labels. Keep 50 for the closest match to cell types.

## Number of HVGs

`--n-hvg` is a number (default 2000). There is no `auto`. Leiden ARI with 50 PCs at 1000 / 2000 / 3000 /
5000 HVGs:

| Dataset | 1000 | 2000 | 3000 | 5000 |
|---|---|---|---|---|
| SHARE-seq brain | 0.684 | 0.668 | 0.698 | 0.693 |
| brain10k | 0.269 | 0.252 | 0.271 | 0.231 |
| BMMC | 0.554 | 0.504 | 0.457 | 0.443 |

The best count differs per dataset, and the differences are within what the Leiden resolution and seed
change. Run time grows steeply with the count (brain10k: 11 s at 1000, 16 s at 2000, 23 s at 3000, 50 s at
5000 HVGs).

## HVG methods

`--hvg-method` (or `--hvg-preset`) picks the method. The default `loess_variance` equals scanpy's
`seurat_v3`: on brain10k it selects the same 2000 genes. The other presets select quite different genes.
brain10k, 2000 HVGs, 50 PCs, compared with the default run:

| Preset | Jaccard of genes | PC subspace cosine (10 PCs) | Leiden ARI | Clusters |
|---|---|---|---|---|
| default (`seurat_v3`) | 1.000 | 1.000 | 1.000 | 30 |
| `seurat` | 0.248 | 0.791 | 0.406 | 29 |
| `cell_ranger` | 0.351 | 0.809 | 0.427 | 34 |
| `pearson_residuals` | 0.305 | 0.758 | 0.394 | 31 |
| `--pca-input pearson_residuals` (default HVGs) | 1.000 | 0.610 | 0.315 | 42 |

These numbers show how different the choices are, not which one is best: there is no ground truth here.
Choose a preset to match another framework. Cutoff selection (`--hvg-min-disp` and similar) ignores
`--n-hvg`; on brain10k it selected 6023 genes and took 73 s instead of 14-16 s, so cap it with
`--hvg-max-genes`.
