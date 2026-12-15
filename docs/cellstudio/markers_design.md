# cellStudio: marker genes and contrasts (design)

Status: design only. Nothing here is built; no schema, backend or frontend change comes with this file.
Evidence: `docs/benchmarks/markers_spike.md` (script `markers_spike.py`, prototype `markers_spike.rs`).
Decisions already taken with the maintainer: Rust engine first (option a), tie-corrected Wilcoxon as the
default, one-vs-rest plus one contrast in the first version, MAST left for a later optional engine.

## 1. The need

`data/martzloff/code/analysis.qmd` runs Seurat `FindAllMarkers` (every cluster against the rest) and
`FindMarkers` (`Ret1` against `Ret2`) with `param_de_test = 'MAST'`, `param_de_logfc = 0.25`,
`param_de_minpct = 0.05`, writes one table per result (xlsx) and plots. cellTools has no differential
expression tool. The user wants: marker genes per cluster, cluster-vs-cluster (or group-vs-group)
contrasts, a table, a volcano and a dot plot, and an export.

## 2. The phase

`markers`, after `cluster`. Same rules as every phase:

- `DEPS["markers"] = ("cluster",)`. `umap` is display only and not a dependency.
- Open, run, lock. It can only be locked after a run with its current parameters and when `cluster` (and
everything upstream) is locked. Nothing depends on `markers` yet; a future annotation phase would.
- It reads the cluster store (`05_cluster.zarr`) read only and does **not** copy it. Other phases copy the
previous store and add to it; a markers table is derived output, and copying a 7k-cell store per run is
waste. Outputs are `06_markers.tsv` and `06_markers.cellMarkers.decisions.json` (section 4).
[To check at implementation: `commands.py` `STORES`/`copy_from` assume every stage writes a store; markers
needs a stage whose output is a TSV. Small change in `commands.py`, none in the Rust store code.]
- It tests genes on `X` of the cluster store: log1p of counts per 10k, all genes kept by `features`
(20,300 in the spike), not only the highly variable ones. The raw counts layer is not needed by the
Wilcoxon test. (A pseudobulk or count-based test would use `layers/counts`.)

## 3. Parameters

Names are workflow field names (`schema.py` style, a `Markers` model). Seurat is the reference for defaults
because the original analysis is Seurat. scanpy equivalents are in the last column.


| field                 | default                                       | meaning                                                                                                                                                                                        | Seurat                                            | scanpy                                          |
| --------------------- | --------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------- | ----------------------------------------------- |
| `groupby`             | `cluster` (store column `leiden`)             | partition the cells are grouped by. Only the cluster labels exist in the store today                                                                                                           | `Idents`                                          | `groupby`                                       |
| `contrasts`           | `[]` = every group against the rest           | list of `{a: [ids], b: [ids] or "rest"}`. `a` and `b` are sets of groups, so cluster-vs-cluster and group-vs-group (`{0,1}` against `{2}`) are the same thing                                  | `FindAllMarkers`; `FindMarkers(ident.1, ident.2)` | `groups`, `reference` (one group each; no sets) |
| `test`                | `wilcoxon`                                    | rank-sum test, normal approximation, tie-corrected with continuity correction (section 5). `mast` is not offered (section 9)                                                                   | `test.use = "wilcox"`                             | `method="wilcoxon"`                             |
| `tie_correct`         | `true`                                        | tie-corrected variance and continuity correction (R `wilcox.test` behaviour). `false` reproduces scanpy's default                                                                              | built in                                          | `tie_correct` (default `False`)                 |
| `logfc_method`        | `seurat`                                      | `seurat`: `log2(mean(expm1 x)+1)` in the group minus the same in the rest. `scanpy`: `log2` of the ratio of `expm1(mean x)` plus 1e-9. The two are different quantities (spike: Spearman 0.61) | `avg_log2FC`                                      | `logfoldchanges`                                |
| `min_logfc`           | `0.25`                                        | minimum absolute log2 fold change to be tested/reported                                                                                                                                        | `logfc.threshold`                                 | none (filter afterwards)                        |
| `min_pct`             | `0.1`                                         | a gene is tested if detected in at least this fraction of the cells of either side. The original analysis used 0.05; Seurat's own default is 0.1                                               | `min.pct`                                         | none (`pts` is only reported)                   |
| `only_pos`            | `true` for one-vs-rest, `false` for contrasts | keep only genes up in group `a`                                                                                                                                                                | `only.pos`                                        | none (filter on the score)                      |
| `max_cells_per_group` | none (all cells)                              | downsample each side to at most this many cells, seeded, before testing. Speeds up and trims the effect of one huge group on p-values                                                          | `max.cells.per.ident`                             | none                                            |


Reported for every tested (contrast, gene): fold change, `pct1`, `pct2`, mean of the log values in each
side, the z score, `p`, and two adjusted p-values: `p_adj_bonferroni` (times the number of genes in the
store, as Seurat does) and `q_bh` (Benjamini-Hochberg within the contrast, scanpy's default). Both are
kept because the spike shows they differ by a large factor (section 5). `seed` is the workflow seed; it
only matters with `max_cells_per_group`.

Filters (`min_logfc`, `min_pct`, `only_pos`) apply to what is **written**; the correction counts all
genes of the store, not only the survivors (Seurat does the same with `nrow(object)`), so the thresholds do
not change a gene's adjusted p-value.

## 4. Outputs

`06_markers.tsv`, one row per (contrast, gene) that passes the filters, sorted by contrast then score:

`contrast`, `group_a`, `group_b`, `gene`, `gene_id`, `n_a`, `n_b`, `pct_a`, `pct_b`, `mean_a`, `mean_b`,
`log2fc`, `z`, `p`, `p_adj_bonferroni`, `q_bh`. For one-vs-rest `contrast` is the group id and `group_b` is
`rest`. Gene names repeat in the store (symbols are not unique, 10x lists such genes); `gene_id` is the
unambiguous key, so the table is keyed by it and the name is for display.

A TSV rather than a zarr group: the table is small (hundreds to a few thousand rows after the filters; at
most clusters x genes, 264k rows, about 30 MB, if the filters are off), a person opens it in R or Excel, and the
frontend can read it as JSON. A zarr group would only be better if later phases needed the full matrix
of statistics; annotation would use the filtered table. `p = 0` (double underflow, `|z| > 38.5`) is
written as `0`, and `z` is the ranking key (section 5).

`06_markers.cellMarkers.decisions.json` follows `contract.md` section 1. Nothing is `auto`, so `resolved`
and `rules` are empty. Proposed contents (keys can be added, not renamed):


| tool (phase)          | resolved | counts                                                                                                                                                                                                   | diagnostics                                                                                                                                                                   |
| --------------------- | -------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| cellMarkers (markers) | none     | `cells` (in the test), `genes_tested`, `contrasts`, `rows` (written), `significant` {contrast: genes with `p_adj_bonferroni < 0.05` after the filters}, `cells_per_group` {group: n, after downsampling} | `test`, `tie_correct`, `logfc_method`, `zero_fraction` (mean share of zeros per gene), `p_underflow` (rows with `p = 0`), `table_tsv` (path), `downsampled` {group: from, to} |


`warnings` (written for a person): a group smaller than 20 cells ("n cells: the normal approximation is
rough; read the p-values of this group as a ranking"); a group that makes up most of the test ("rest is
92% of the cells: p-values are dominated by sample size"); any downsampling; a contrast whose two sides share
a group.

## 5. Statistics and what the spike showed

- One test per (group, gene) against the rest, rank-sum with the normal approximation. Ties cannot be
avoided (log-normalised sparse counts: 87% of the values of a gene are one tied zero), so exact p-values
are out; the approximation is the only option. For a group of 12 cells (the smallest at resolution 0.4)
it is rough.
- Tie handling changes the result, not just the p-values. scanpy's default has no tie correction; the
tie-corrected z is a median 3 times larger (5th to 95th percentile 1.04 to 24) and the top-50 gene lists share
only 22.8 genes on average (minimum 4) with scanpy's default. scanpy with `tie_correct=True` gives the
same top 50 and the same ranking as the Rust tie-corrected statistic. We default to the tie-corrected test
because it is the one the original analysis family (R) uses, and report the variant in decisions.json.
- Rust (scanpy formula) and scanpy agree to single precision (z to 4e-6, p to a relative 5e-7).
The tie-corrected statistic matches scipy `mannwhitneyu(use_continuity=True, method="asymptotic")`
(max difference in z 6e-5 over 300 random pairs).
- p underflows to exactly 0 for 561 of 263,900 pairs (tie-corrected). Rank by `z`, not by `p`, and show `p` as
`< 1e-300` in the UI.
- Correction changes the call massively: per cluster, 693 to 9,908 genes pass Bonferroni (x20,300) and 2,051 to
13,318 pass BH at 0.05, out of 20,300; with the Seurat filters (`min_pct` 0.05, log2FC > 0.25) 43 to 1,588
remain. The number of "significant" genes is a statement about sample size, not biology (section 6).
- Cost: Rust prototype 2.3 s (8 threads) and 250 MB against scanpy 76 s and 645 MB on 6,980 cells, 13 clusters, on a
host with load average about 330 of 128 cores. The Rust cost is one sort per gene, independent of the
number of groups. Scaling to more cells was not measured; it is O(nnz log) in time and linear in nnz in
memory [INFERENCE from the algorithm and the 250 MB at 18 M non-zeros].
- A pair contrast takes 1.6 s in Rust (the other cells are dropped, tie term recomputed on the pair).

## 6. Pseudobulk caveat: what the p-values mean

The cells of a library are not independent samples. They come from one animal, one dissociation, one
capture; the unit of replication is the sample, not the cell. The Wilcoxon (and MAST, Seurat's default
test family) treat 7,000 cells as 7,000 replicates, so the p-values answer "are these two groups of cells
different in this one library", not "would a new animal show it". Consequences we state in the UI and in
the output rather than hide:

- Clusters are defined from the same expression data that is then tested: the genes that separate the
clusters are tested for separating them. The p-values are inflated by construction. There is no
correction for that ("double dipping").
- Large groups give tiny p-values for tiny effects: in the spike 693 to 9,908 of 20,300 genes per cluster pass
Bonferroni. Use `log2fc`, `pct_a`/`pct_b` and the ranking, and treat `p` as a sorting aid.
- Group of a few cells (12 in the spike): the normal approximation is rough, and `p_adj_bonferroni`
still lists hundreds of genes; the warning says so.
- Group-vs-group contrasts between **conditions** with several samples are where this bites most. Cells of
one sample are correlated, so the test overstates certainty. The correct analysis is pseudobulk: sum counts
per (sample, group), then a count model (edgeR, DESeq2, limma-voom) with samples as replicates. This
design does not implement it, because the cluster store has no sample column (one library per
workflow) and the tool would have to add count models. If a sample column arrives (integration or
multi-library work), pseudobulk is the right next test (it uses `layers/counts`).

The UI shows a fixed note above the table: "p-values treat every cell as an independent sample. Use them to
rank genes, not as evidence for a population-level effect." The decisions.json warns when one side is
tiny or dominant, as above.

## 7. What the UI shows

A Markers page, same layout as the other phases: parameter form on the left, results on the right,
Run/Lock/Reopen as usual.

- **Table**: per contrast, sortable and filterable (gene name, minimum `log2fc`, maximum `p_adj`, minimum
`pct`). Rows come from the TSV as JSON, paged. Shows `p` as `<1e-300` when `p = 0`. Selecting rows
feeds the plots.
- **Volcano**: `log2fc` against `-log10(p_adj)` (or `z` when p underflows) for the chosen contrast, with
threshold lines at `min_logfc` and the adjusted p cut-off; clicking a point selects the gene.
- **Dot plot**: top N genes per group (N = 5 by default) by `z` among the filtered rows; dot size is `pct`,
colour the mean log expression, columns are the groups. The size and colour of every (gene, group) cell,
including groups where the gene is not a marker, come from the backend reading `X` for the shown genes,
not from the TSV (which holds only rows that passed the filters).
- **Export**: download of the full table as TSV (and CSV from the same data) for the whole run or a contrast.
The original analysis wrote xlsx; if wanted that is a client-side or server-side convert of the same table
(question 3). The workflow file records the contrasts and parameters, so the table is regenerable.
- **Decisions panel**: the decisions.json (counts, warnings, diagnostics), as on other pages.

Data endpoints (new, following contract section 4): `GET /api/data/markers/table?contrast=&offset=&limit=`
(JSON rows), `markers/volcano?contrast=` (columns `log2fc`, `z`, `p_adj`, `gene`),
`markers/dotplot?genes=` (mean and pct per gene and group). The mock must return the same shapes
(`test_shapes.py`).

## 8. Lock, stale, run hash

The run hash is built as for every phase: phase name, input fingerprint, seed, the parameters of the tool
(`group`, `contrasts`, `test`, `tie_correct`, `logfc_method`, `min_logfc`, `min_pct`, `only_pos`,
`max_cells_per_group`) and the hashes of the upstream phases (`cluster` and what it depends on).

- Reopening `cluster` (or anything upstream) makes a locked `markers` **stale**: the cluster ids a contrast
refers to may mean different cells. The contrasts are labels, so a stale markers phase may name clusters
that no longer exist; the form must show a stale/invalid contrast rather than silently drop it.
- Editing `markers` never changes upstream hashes. Changing `seed` changes every hash as usual; the markers
output only differs for it when `max_cells_per_group` is set.
- `markers` is not a dependency of anything, so running or reopening it blocks nothing. It is the first leaf
phase after `cluster`; `umap` stays display only.
- The workflow decision log records lock and reopen as for other phases.

## 9. MAST and hurdle models

MAST fits, per gene, a hurdle model: a logistic regression for detection (zero or not) and a Gaussian
regression on the positive log values, both with a cell covariate (the cellular detection rate, the number of
genes detected), and tests the group coefficient in both parts jointly (likelihood ratio, chi-square with 2 d.f.). A Rust version needs, per
gene and contrast: IRLS logistic fit (with a guard for separation), OLS with the covariates, the combined
LRT, the CDR covariate, and a shrinkage option to reproduce MAST's default behaviour; plus validation against the R
package on the martzloff data, since there is no reference implementation in Python we can call. The
numbers will differ from Wilcoxon (log fold change from the model coefficients, p-values from the 2 d.f. test).

Skip it in the first version. It costs the most of anything listed here, it needs the R package as an
oracle, and it carries the same independence caveat (section 6): it is a different test of the same cells,
not a way to fix pseudobulk. If later wanted, it is added as `test = "mast"` behind an `engine` field
(subprocess to R MAST, or a native Rust port once validated), with the Wilcoxon default unchanged.

## 10. Options


|                                                              | (a) Rust `cellMarkers`                                                                                         | (b) Python scanpy stage behind `engine`                                                                            | (c) both                         |
| ------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------ | -------------------------------- |
| runtime on the spike                                         | 2.3 s                                                                                                          | 51 to 94 s (plus start-up)                                                                                         | both                             |
| memory                                                       | 250 MB                                                                                                         | 645 MB                                                                                                             | both                             |
| dependencies                                                 | none beyond the tool crate (rayon and libm built offline in the spike)                                         | scanpy (plus numba) in every environment                                                                           | both                             |
| tie-corrected + continuity by default                        | native                                                                                                         | `tie_correct=True` gives the same ranking, but no continuity correction (fold change and filters are ours to code) | yes                              |
| Seurat-style filters, log2FC, max cells, contrasts with sets | native, one code path                                                                                          | `rank_genes_groups` has none of them: they are re-implemented on top                                               | native                           |
| consistency with the other tools                             | same pattern (zarr in, decisions.json, TSV out)                                                                | like `umap`                                                                                                        | yes                              |
| work                                                         | tool crate (reader of the CSR/CSC, sort-based ranks, test, filters, TSV, decisions.json, tests) plus the phase | a small stage and scanpy-to-TSV mapping                                                                            | the sum, plus a cross-check test |


Recommendation: (a). The spike prototype is already a single pass of about 200 lines doing the one-vs-rest test, fold
change and detection fraction, and the pair contrast; the scanpy path is 30 to 40 times slower, brings
numba into a tool-chain that is otherwise Rust, and does not implement the Seurat-style options (min pct,
max cells, only positive, group sets) the user asked for. Use scanpy `tie_correct=True` as a **test-only
oracle** for the Rust statistic (scanpy is already in the test extra), not as an engine. (b) is a
fallback if Rust time cannot be found; (c) is not worth it before a second consumer exists. The
maintainer's answer to this was (a).

Remaining work for (a), in order (the size is an estimate): the Rust tool (about 2 to 3 days including tests
against scanpy and scipy), the phase in the workflow model and commands (`schema.py`, `state.py` DEPS,
`commands.py`, run through the existing tool wrapper pattern; about half a day), the backend routes and
the mock with matching shapes (about 1 day), the Markers page with table, volcano and dot plot (about 2 to
3 days, the plots are the bulk), docs and tests (about 1 day).

## 11. Questions for the maintainer before implementation

1. **Default `min_pct` and `min_logfc`**: Seurat's 0.1 and 0.25, or the original analysis's 0.05 and 0.25? This
 design says 0.1 (Seurat) with 0.05 as a one-line change.
   1. Use min\_pct of 0.08
2. **Default fold change**: `seurat` (as in the original) or `scanpy`? They differ strongly (section 3).
   1. seurat.
3. **Export**: is TSV/CSV enough, or must it be xlsx like `Markers_*.xlsx` in the original?
   1. XLSX only if we can rely on some crate for it.
4. **Contrasts form**: free sets of clusters (`{0,1}` against `{2}`) from a form with checkboxes, or only
 one cluster against one cluster plus rest? Sets cost nothing in the engine; the cost is UI.
   1. yes I think sets will be important.
5. **Groups beyond clusters**: any obs column (condition, sample, annotation) needs metadata the store does
 not have. Is that in scope with this phase, or with annotation/integration later?
   1. yes fold this now
6. **Pseudobulk**: stay out for now (as designed), or plan a sample column and a count-model test as the
 second step?
   1. enable support for it
7. **p-value reporting**: both Bonferroni (x all genes) and BH as written, or only one, to avoid choosing for the
 user?
   1. BH only
8. **Output store**: markers outside the store as a TSV (as designed) or a table inside the zarr so a later
 annotation tool finds it next to the cells?
   1. TSV/CSV/XLSX for now.
9. **MAST engine**: confirmed later and optional (as answered); does it use R as a subprocess when added?
   1. add it now, via subprocess
10. **Download and plot of all genes**: write rows that fail the filters too (264k rows, 30 MB) so the
 volcano shows the whole cloud, or only the passing rows?
    1. both, with an option. by default only passing rows.

## 12. Not changed by this spike

Docs only: this file, `guide.md` (limits and phases list) and `contract.md` section 6 point here. No code
under `src/`, no schema, no frontend, no mock. The benchmark script is under `docs/benchmarks/` and
builds its own Rust prototype under a scratch directory.