# Marker genes (`cellMarkers`)

The Markers phase runs after Cluster. For each contrast it tests every gene that passes a pre-filter and
writes one row per tested gene. It reads the cluster store (`05_cluster.zarr`, `X` = log1p normalised, all
genes) and never changes it. Outputs: `06_markers.tsv`, the same table as `06_markers.csv`, and
`06_markers.cellMarkers.decisions.json`.

On the command line:

```bash
cellMarkers -i 05_cluster.zarr -o 06_markers.tsv --contrast 0,1:2 --contrast 3:rest
```

## Contrasts and groups

- **groupby** (default `leiden`): the column that defines the groups. It is a column of the cluster store, or a
  column of the metadata file. A column with more than 100 values cannot group.
- **metadata** (default none): a TSV with the barcode in the first column and one column per grouping (sample,
  condition). The file is read when the run starts, and its content is part of the run hash.
- **contrasts** (default: every group against the rest): each contrast is `A:B`. `A` is one or more group
  labels separated by commas. `B` is a set of labels or the word `rest` (every cell not in `A`). A group cannot
  be on both sides. In a label, escape `,`, `:`, `\`, `@` and `=` with a backslash (`'a\,b:rest'`). A contrast
  can be limited to cells with given values in another column ("only inside"); its label is then
  `<a> vs <b> in <column>=<values>`.

## Which genes are tested

A gene is tested in a contrast if both conditions are true:

1. It is detected (`X > 0`) in at least `min_pct` of the cells of one side.
2. Its log2 fold change is at least `min_logfc` (with `only_pos`), or its absolute value is at least
   `min_logfc` (without `only_pos`).

This is the Seurat pre-filter. The other genes are not tested and are not written unless `write_all` is on.

| parameter | default | meaning and when to change it |
|---|---|---|
| `min_pct` | 0.08 | Between Seurat's 0.1 and 0.05. Lower it to keep rare markers; raise it for a shorter, faster list. |
| `min_logfc` | 0.25 | Seurat's `logfc.threshold`. Set 0 to test every detected gene (slower, longer table). |
| `only_pos` | on | On: only genes higher in side A, so `a vs b` lists markers of `a`. Off: genes higher in B are listed too, with a negative log2fc. Seurat's `only.pos` is off. |
| `max_cells_per_group` | none | Downsamples each side to at most N cells (seeded) before every statistic. Use it to speed up large data sets. |
| `write_all` | off | Also writes the untested genes, for a full volcano plot. The file grows to contrasts x genes rows. |

## Fold change

- `logfc_method = seurat` (default): `log2(mean(expm1 x) + 1)` in A minus the same in B, like Seurat's
  `avg_log2FC`.
- `logfc_method = scanpy`: `log2((expm1(mean x_A) + 1e-9) / (expm1(mean x_B) + 1e-9))`, like scanpy's
  `rank_genes_groups`.

## Tests

- **wilcoxon** (default): a rank-sum test per gene. With `tie_correct` on (default), the variance is
  tie-corrected and a continuity correction is used, as in R `wilcox.test`. Off gives scanpy's default (no tie
  term, no continuity correction). `z` is positive when the gene is higher in A.
- **mast**: the MAST hurdle model (`~ group + cdr`, likelihood-ratio test). It runs in R and needs R with the
  MAST package. A gene whose model does not converge gets `p = 1`.
- **pseudobulk**: edgeR on per-sample sums of the raw counts (quasi-likelihood F test). It runs in R and needs
  R with edgeR. Parameters, used only by this test:
  - `sample` (required): the column that names the sample of each cell, at most 100 values. Each
    (sample, side) pair is one replicate.
  - `min_cells` (default 10): a (sample, side) profile with fewer cells is dropped. If fewer than 3 samples
    are left on a side, the run is refused.
  - `design` (default `auto`): `sample+group` when every kept sample has cells on both sides, else `group`.

For mast and pseudobulk, `z` is the normal score of the test p-value, signed by log2fc. The R binary is
`$CELLMARKERS_RSCRIPT` if set, else `Rscript` on `PATH`. If R or the package is missing, the run stops with a
message such as `pseudobulk needs R with edgeR; not available in this image`. Use pseudobulk when you have
biological replicates and want p-values at the sample level.

## Multiple testing and the p-value caveat

`p_adjust` sets the correction, per contrast, over all genes of the store (as Seurat does), not only the tested
ones:

- `bh` (default): Benjamini-Hochberg. It controls the false discovery rate and assumes independence or
  positive dependence between genes.
- `holm`: it controls the family-wise error rate under any dependence and is never less powerful than
  Bonferroni.

**Caveat.** With wilcoxon and mast, every cell counts as an independent sample, and the clusters were found
in the same data. These p-values are therefore too small. Use them to rank genes together with the fold
change, not as proof of a difference. Pseudobulk p-values come from sample-level counts and do not have the
first problem.

## Score

Per contrast, over the tested rows with `p_adj < 0.05`:

```
score = minmax((minmax(-log10 p_adj) * 3 + minmax(|log2fc|) * 7) * pct_a * (1 - pct_b))
```

with `minmax(v) = (v - min) / (max - min)` over those rows and `p_adj = 0` clamped to `1e-300`. A score near 1
means a strong, specific marker: large fold change, small p_adj, detected in most cells of A and few of B. The
same formula is in [`docs/tutorials/marker_score.py`](../tutorials/marker_score.py).

## Output columns

| column | meaning |
|---|---|
| `contrast`, `group_a`, `group_b` | contrast label (`3 vs rest`, `0+1 vs 2`) and the labels of each side |
| `gene`, `gene_id` | gene symbol and an unambiguous id |
| `n_a`, `n_b` | cells per side (after downsampling) |
| `pct_a`, `pct_b` | fraction of cells with `X > 0` |
| `mean_a`, `mean_b` | mean of `X` (log1p normalised) |
| `log2fc` | per `logfc_method` |
| `z`, `p`, `p_adj` | test statistic, two-sided p-value, adjusted p-value (empty when not tested) |
| `score` | marker score from 0 to 1 (empty when not scored) |
| `tested` | true if the gene passed the pre-filter |
| `p_adj_method` | `bh` or `holm` |

Rows: contrasts in the given order; inside a contrast, the scored rows by score, then the other tested rows by
`z`, then the untested rows (with `write_all`).
