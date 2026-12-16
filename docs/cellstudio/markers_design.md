# cellStudio: marker genes and contrasts (design)

Status: decided. Stage 0 of the build; `markers_contract.md` is the exact contract. Nothing is built yet.
Evidence: `docs/benchmarks/markers_spike.md` (script `markers_spike.py`, prototype `markers_spike.rs`).
Decisions are listed in section 11: Rust engine, tie-corrected Wilcoxon, free contrast sets, `bh` or `holm`
adjustment, TSV and CSV output, groups from metadata, pseudobulk and MAST (via R) as later stages.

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

Workflow field names (`schema.py` style, a `Markers` model). Defaults follow Seurat; scanpy equivalents in
brackets. The exact defaults and guide texts are in `markers_contract.md`.

- `groupby` = `leiden`: the store column the cells are grouped by (the cluster ids). Stage 4 adds columns from a
  metadata file.
- `contrasts` = `[]`: list of `{a: [ids], b: [ids] or "rest"}`; `[]` means every group against the rest
  (`FindAllMarkers`; scanpy `groups`, `reference` take one group each).
- `test` = `wilcoxon`: rank-sum, normal approximation, tie-corrected, continuity correction (section 5).
  Stages 5 and 6 add `pseudobulk` and `mast`.
- `tie_correct` = `true`: `false` reproduces scanpy's default (no tie term, no continuity correction).
- `logfc_method` = `seurat`: `log2(mean(expm1 x)+1)` in `a` minus the same in `b` (`avg_log2FC`). `scanpy`:
  `log2` of the ratio of `expm1(mean x)` plus 1e-9. The two differ (spike: Spearman 0.61).
- `min_logfc` = 0.25 (`logfc.threshold`). `min_pct` = 0.08 (`min.pct`): a gene is tested if detected in at least
  this fraction of the cells of either side. Seurat's own default is 0.1, the original analysis used 0.05.
- `only_pos` = `true`: test only genes up in `a` (`only.pos`; Seurat's own default is false).
- `max_cells_per_group` = none: downsample each side to at most this many cells, seeded, before testing.
- `p_adjust` = `bh`: `bh` or `holm`.
- `write_all` = `false`: write every detected gene instead of tested genes only (section 4).

**Which genes are tested.** A gene is tested if it passes `min_pct` and the fold-change filter (`|log2fc| >=
min_logfc`, or `log2fc >= min_logfc` with `only_pos`). This is Seurat's pre-filter. Genes that fail it are not
tested.

**Multiple testing.** One column `p_adj` next to `p` and `z`, computed per contrast over all genes of the store
(m = number of genes in the store, as Seurat counts `nrow(object)`). Untested genes count as `p = 1` and rank
last, so they never change the adjusted value of a tested gene. Ranking: `p` ascending, ties and `p = 0` by `|z|`
descending, then gene index.

- `bh`: `p_adj(i) = min(1, min over j >= i of m p_(j) / j)`. Controls the false discovery rate; assumes
  independence or positive dependence.
- `holm`: `p_adj(i) = min(1, max over j <= i of (m - j + 1) p_(j))`. Controls the family-wise error rate under any
  dependence and is never less powerful than Bonferroni.

Cells are not independent samples and the clusters were defined from the same data, so any of these p-values are
inflated and meant for ranking (section 6). `seed` only matters with `max_cells_per_group`.

## 4. Outputs

`06_markers.tsv` and `06_markers.csv` (the same table), plus `06_markers.cellMarkers.decisions.json`. Columns,
order and types are in `markers_contract.md`. Per (contrast, gene): `n_a`, `n_b`, `pct_a`, `pct_b`, `mean_a`,
`mean_b`, `log2fc`, `z`, `p`, `p_adj`, `score` (Martzloff marker score, see `markers_contract.md`), `tested`, and the `p_adj_method` used. The `contrast` column is
`<a> vs <b>` (sets joined by `+`, `rest` for the complement), so the default is `3 vs rest`. Gene names repeat in
the store; `gene_id` is the key and `gene` is for display.

A file rather than a zarr group: the table is small after the filters, people open it in R or Excel, and the
frontend reads it through the server. `p = 0` (double underflow, `|z| > 38.5`) is written as `0` and `z`
ranks it. With `write_all = false` only tested rows are written (those passing `min_pct`, `min_logfc` and
`only_pos`); with `write_all = true` every gene detected in at least one cell of the contrast is written, the
untested ones with `tested = false` and empty `z`, `p`, `p_adj` (up to clusters x genes rows, about 30 MB).

**xlsx is not built.** The only candidate, `rust_xlsxwriter` (MIT or Apache-2.0, maintained, write only), is not in
the offline crate registry of this host, and it pulls `zip` with it. The build must work offline, and CSV opens in
Excel. Revisit if a user needs formatted workbooks.

`decisions.json` follows `contract.md` section 1. Nothing is `auto`, so `resolved` and `rules` are empty. Counts,
warnings and diagnostics (including the `p_adjust` method, its rule and the p-value caveat) are listed in
`markers_contract.md`. Warnings: a group under 20 cells, a side that is most of the test, any downsampling.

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
- Group of a few cells (12 in the spike): the normal approximation is rough, and `p_adj` still lists hundreds
  of genes; the warning says so.
- Group-vs-group contrasts between **conditions** with several samples are where this bites most. Cells of
  one sample are correlated, so the test overstates certainty. The correct analysis is pseudobulk: sum counts
  per (sample, group), then a count model (edgeR, DESeq2, limma-voom) with samples as replicates. It is stage 5
  of the build: it needs a sample column from the metadata file of stage 4 and uses `layers/counts`.

The UI shows a fixed note above the table and next to the `p_adjust` choice: "p-values treat every cell as an
independent sample, and the clusters were defined from the same data. Use them to rank genes, not as evidence
for a population-level effect." The decisions.json carries the same text and warns when one side is tiny or
dominant, as above.

## 7. What the UI shows

A Markers page, same layout as the other phases: parameter form on the left, results on the right,
Run/Lock/Reopen as usual.

- **Contrasts form**: a preset button "every cluster vs rest" (the default, also what an empty list means) and
  an editable list of contrasts; each one has checkbox sets for `a` and for `b` (or "rest"). A cluster cannot be
  in both sets.
- **Table**: per contrast, sortable, filterable (gene name search, minimum `log2fc`, maximum `p_adj`, minimum
  `pct`), paged from the server. `p = 0` is shown as `<1e-300`. Export buttons: TSV and CSV (whole run or the
  chosen contrast). The p-value caveat (section 6) is printed above the table.
- **Volcano**: `log2fc` against `-log10(p_adj)` of the chosen contrast (`z` replaces it when `p` underflows),
  threshold lines at `min_logfc` and 0.05, titled with the method (`p_adj (BH)`); untested genes sit on the
  baseline when `write_all` was on. Clicking a point selects the gene.
- **Dot plot**: top N genes per group (N = 5) by `z` among tested rows; dot size is `pct`, colour the mean log
  expression; columns are the groups. The values for every (gene, group), also where the gene is no marker, come
  from the backend reading `X` for the shown genes.
- **p_adjust choice**: the field's guide states what BH and Holm control and repeats the caveat that the
  p-values are inflated and meant for ranking.
- **Decisions panel**: the decisions.json, as on other pages.

The shapes of the endpoints are in `markers_contract.md`; the mock returns the same ones (`test_shapes.py`).

## 8. Lock, stale, run hash

The run hash is built as for every phase: phase name, input fingerprint, seed, every parameter of the phase
(`groupby`, `contrasts`, `test`, `tie_correct`, `logfc_method`, `min_logfc`, `min_pct`, `only_pos`,
`max_cells_per_group`, `p_adjust`, `write_all`; from stage 4 the fingerprint of the metadata file) and the hashes
of the upstream phases (`cluster` and what it depends on). `threads` is not hashed. The cache applies to the
phase (`cache.md`): the entry holds `06_markers.tsv`, `.csv` and the decisions.json.

- Reopening `cluster` (or anything upstream) makes a locked `markers` **stale**: the cluster ids a contrast
  refers to may mean different cells. A stale contrast that names a cluster that no longer exists is shown with a
  "no such cluster" mark in the form, never dropped; running is refused until the user fixes it.
- Editing `markers` never changes upstream hashes. `seed` changes every hash as usual; the markers output only
  differs for it when `max_cells_per_group` is set.
- `markers` is a leaf: running or reopening it blocks nothing. `umap` stays display only.
- The workflow decision log records lock and reopen as for other phases.

## 9. MAST and hurdle models (stage 6)

MAST fits, per gene, a hurdle model: a logistic regression for detection (zero or not) and a Gaussian
regression on the positive log values, both with the cellular detection rate as covariate, and tests the group
coefficient in both parts jointly (likelihood ratio, chi-square with 2 d.f.). There is no reference
implementation we can call from Python or Rust, so `test = "mast"` runs the R package in a subprocess: the tool
exports the subset (genes passing `min_pct`, cells of the contrast) as MTX plus a metadata TSV, an R script from
the repo fits it, and the result is read back into the same table and decisions.json (rule string, R and MAST
versions, number of genes that failed to converge). Where R or MAST is missing the phase answers 409 with
"mast needs R with MAST; not available in this image". A native Rust port is not planned. MAST carries the same
independence caveat as every test here (section 6): it is a different test of the same cells.

## 10. Decision: Rust `cellMarkers`

Option (a) of the first version: a Rust tool, `cellMarkers-rs`, with a Python wrapper `cellMarkers` like the other
tools. scanpy (51 to 94 s on the spike, 645 MB, no Seurat-style options) stays a test-only oracle
(`rank_genes_groups(tie_correct=True)`), not an engine. The spike prototype (2.3 s, 250 MB, 8 threads, host load
327 of 128 cores) is the starting point. Build order:

1. Stage 1: the Rust tool and its tests (tie-corrected statistic against scipy and scanpy, filters, sets, max
   cells, both `p_adjust` methods).
2. Stage 2: `Markers` model, phase, backend routes and download.
3. Stage 3: the Markers screen (table, volcano, dot plot) and the mock.
4. Stage 4: groups from a metadata file. Stage 5: pseudobulk. Stage 6: MAST.

Stages 1 to 3 are built in parallel against `markers_contract.md`; stages 4 to 6 follow one by one.

## 11. Decided (maintainer answers to the questions of the first version)

1. Defaults: `min_pct` 0.08, `min_logfc` 0.25, `logfc_method` `seurat`, test `wilcoxon` tie-corrected with
   continuity correction (`tie_correct = false` reproduces scanpy's default).
2. Contrasts are free sets of clusters (`{a: [ids], b: [ids] | "rest"}`) from a checkbox form; the default is every
   cluster against the rest.
3. One adjusted p-value column, `p_adj`, with `p_adjust` = `bh` (default) or `holm`; the method is recorded in
   decisions.json and shown in the UI and the exports (section 3).
4. Output is a file (`06_markers.tsv`, `.csv`), not a zarr group. `.xlsx` is not built (section 4).
5. `write_all` (default false) writes every detected gene so the volcano shows the whole cloud.
6. Groups beyond clusters (stage 4) and pseudobulk (stage 5) are in scope. MAST (stage 6) is a subprocess to R.
7. Everything else stands: Rust engine, no store copy, `DEPS["markers"] = ("cluster",)`, run hash, stale on upstream
   reopen, decisions.json per `contract.md` section 1, rows keyed by `gene_id`.

Open until the maintainer answers (see `markers_contract.md`, "Open design questions"): where group metadata
comes from (stage 4), which pseudobulk test (stage 5), where the MAST orchestration lives (stage 6).

## 12. Not changed by this spike

Docs only: this file, `guide.md` (limits and phases list) and `contract.md` section 6 point here. No code
under `src/`, no schema, no frontend, no mock. The benchmark script is under `docs/benchmarks/` and
builds its own Rust prototype under a scratch directory.