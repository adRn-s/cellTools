# cellStudio markers: build contract (stages 1 to 3)

Single source for the three parallel builds: `cellMarkers` (Rust tool, Agent A), the workflow model and backend
(Agent B), the Markers screen and the mock (Agent C). The reasoning is in `markers_design.md`; where the two
differ, this file wins. Nothing here may be renamed without telling the other two. Keys and columns can be added.

Fixed names: phase `markers`; tool `cellMarkers` (Python wrapper) over `cellMarkers-rs` (Rust binary);
output `06_markers.tsv`; `STORES["markers"] = "06_markers.tsv"`; `TOOLS["markers"] = "cellMarkers"`;
`DEPS["markers"] = ("cluster",)`; `PHASES` gets `"markers"` last (after `cluster`; `umap` stays display only).

## 1. CLI of `cellMarkers-rs` (the wrapper `cellMarkers` passes every argument through, like `cellCluster`)

```
cellMarkers-rs -i <cluster store .zarr> -o <out .tsv> [options]
```

| flag | type | default | meaning |
|---|---|---|---|
| `-i`, `--input` | path | required | cluster store (`05_cluster.zarr`). Read only; never written, never copied. `X` = log1p normalised, all genes |
| `-o`, `--output` | path | required | the TSV to write; must end in `.tsv`. Siblings written next to it: `<stem>.csv` (same table) and `<stem>.cellMarkers.decisions.json` (`stem` = path without `.tsv`) |
| `--groupby` | str | `leiden` | obs column of the store holding the groups; must be categorical (strings, or integers read as labels) |
| `--contrast` | `A:B`, repeatable | none | one contrast. `A` and `B` are comma-separated group labels; `B` may be the word `rest` (all cells not in `A`, including groups named in no contrast). No `--contrast` at all means every group against `rest`, in group order. `,`, `:`, `\`, `@` and `=` inside a label or column name are escaped with a backslash (`'a\,b:rest'`); shell quotes do not replace this, the shell strips them before the tool sees the text. The two sides must not share a group and neither may be empty: exit 2. The `--help` text must state the backslash rule with this example, and `Usage: --contrast 0,1:2 --contrast 3:rest` |
| `--test` | `wilcoxon` | `wilcoxon` | `wilcoxon`, `mast` or `pseudobulk` (the last two run R, section 10) |
| `--tie-correct` | `true`\|`false` | `true` | `true`: tie-corrected variance and continuity correction (R `wilcox.test`, scipy `mannwhitneyu(use_continuity=True, method="asymptotic")`). `false`: scanpy's default, no tie term and no continuity correction |
| `--logfc-method` | `seurat`\|`scanpy` | `seurat` | `seurat`: `log2(mean(expm1 x)+1)` in A minus the same in B. `scanpy`: `log2((expm1(mean x_A)+1e-9)/(expm1(mean x_B)+1e-9))` |
| `--min-logfc` | float >= 0 | `0.25` | fold-change filter, on `log2fc` |
| `--min-pct` | float in [0,1] | `0.08` | a gene is tested if `max(pct_a, pct_b) >= min_pct` |
| `--only-pos` | `true`\|`false` | `true` | `true`: test only genes with `log2fc >= min_logfc` (up in A); `false`: `abs(log2fc) >= min_logfc` (also genes down in A) |
| `--max-cells-per-group` | int >= 1 | none | each side of a contrast is downsampled to at most N cells, seeded and deterministic for (seed, contrast order, input), before every statistic including `n_a`, `pct`, `mean` |
| `--p-adjust` | `bh`\|`holm` | `bh` | section 3 |
| `--write-all` | flag | off | write every gene detected in at least one cell of the contrast, tested or not; off: tested genes only |
| `--seed` | u64 | as `cellCluster-rs` | only used by the downsampling |
| `-p`, `--threads` | int | as `cellCluster-rs` | rayon threads |

Exit codes: 0 done; 1 runtime error (message on stderr); 2 invalid arguments or input (unknown group, shared
group, missing column, `.tsv` missing). Messages name the contrast, e.g.
`contrast "2:0,2": group "2" is on both sides`. Progress and warnings go to stderr; stdout stays empty.

A gene is **tested** in a contrast if it passes `min_pct` and the fold-change filter above (Seurat's pre-filter).
Everything else in the contrast is **untested**. Detected = `X > 0`. `pct`, `mean`, `log2fc`, `n` are computed on
the cells left after downsampling. `z` is positive when the gene is higher in A.

## 2. `06_markers.tsv` and `06_markers.csv`

UTF-8, one header row, `\n` line ends, TSV tab separated, CSV RFC 4180 (comma, quotes when needed). No comment
lines. Missing value = empty field. Booleans are `true`/`false`. Strings never contain a tab or newline (replaced
by a space). Floats are shortest round-trip decimal, exponent form (`1.5e-300`) when `abs(x) < 1e-4`; `p = 0` is
written `0`. Columns, in this order:

| column | dtype | meaning |
|---|---|---|
| `contrast` | str | `<a> vs <b>`: labels of each side joined by `+`, `rest` for the complement: `3 vs rest`, `0+1 vs 2` |
| `group_a` | str | labels of side A joined by `+` |
| `group_b` | str | labels of side B joined by `+`, or `rest` |
| `gene` | str | gene symbol (not unique) |
| `gene_id` | str | unambiguous key |
| `n_a`, `n_b` | int | cells per side after downsampling |
| `pct_a`, `pct_b` | float in [0,1] | fraction of cells with `X > 0` |
| `mean_a`, `mean_b` | float | mean of `X` (log1p normalised) |
| `log2fc` | float | per `--logfc-method` |
| `z` | float, may be empty | wilcoxon: normal score of the rank-sum test. mast and pseudobulk: \|z\| equivalent of the test p (`qnorm(p/2, lower=FALSE)`), signed by `log2fc`; empty when untested |
| `p` | float, may be empty | two-sided p-value; empty when untested; `0` on underflow |
| `p_adj` | float, may be empty | adjusted `p` (section 3); empty when untested |
| `score` | float 0 to 1, may be empty | marker score (below); empty when not scored |
| `tested` | bool | passed `min_pct` and the fold-change filter |
| `p_adj_method` | str | `bh` or `holm`, every row |

Row order: contrasts in the order given (default: group order), then within a contrast the scored rows by `score`
descending, then the other tested rows by `z` descending, then untested rows (only with `--write-all`) by gene
index. Without `--write-all` every row has `tested = true`. Both files hold the same rows.

**Score.** Per contrast, over the tested rows with `p_adj < 0.05` (the rows a marker list keeps), as in the reference
analysis (`docs/tutorials/marker_score.py`):
`score = minmax((minmax(-log10 p_adj) * 3 + minmax(|log2fc|) * 7) * pct_a * (1 - pct_b))`, with `minmax(v) = (v - min) / (max - min)`
over those rows, `pct` as fractions and `p_adj = 0` clamped to `1e-300`. One scored row, or a constant term, gives 0.
Rows outside the set have an empty `score`. The weights are fixed (3 for significance, 7 for effect size, as in the reference);
the rule is in `diagnostics.score_rule`. Note on the R original: in `_setup.Rmd` the pipe binds tighter than `*`, so
its `minmax` only reaches the last factor; we follow the documented formula, which scales the whole product.

## 3. Multiple testing (`--p-adjust`)

Per contrast, over `m` = the number of genes in the store (Seurat's `nrow(object)`), not the number tested.
Untested genes are p = 1 and rank after every tested gene, so they never change a tested gene's `p_adj`; the tool
therefore needs only the tested p-values. Tested genes are ranked by `p` ascending, ties and `p = 0` by `abs(z)`
descending, then gene index; `i` below is the 1-based rank.

- `bh`: `p_adj(i) = min(1, min over j >= i of m * p_(j) / j)`.
- `holm`: `p_adj(i) = min(1, max over j <= i of (m - j + 1) * p_(j))`. Tied p-values get rank order from the rule
  above, so they may differ (as `p.adjust` in R); `p = 0` gives `p_adj = 0`.

Tests compare `bh` with `scipy.stats.false_discovery_control` (on the tested p-values padded with ones up to `m`)
and `holm` with a plain numpy reference of the formula, including ties, `p = 0` and untested genes.

## 4. `06_markers.cellMarkers.decisions.json`

Per `contract.md` section 1 (`schema` 1, `tool` `cellMarkers`, `phase` `markers`, `version`). `resolved` and
`rules` are `{}`. Contrast labels are the `contrast` column strings.

```json
{"schema": 1, "tool": "cellMarkers", "version": "0.0.0", "phase": "markers",
 "resolved": {}, "rules": {},
 "counts": {"cells": 6980, "groups": 13, "contrasts": 13, "rows": 4120,
            "genes_tested": {"0 vs rest": 310},
            "significant": {"0 vs rest": 290},
            "cells_per_group": {"0": 812},
            "contrast_cells": {"0 vs rest": {"a": 812, "b": 6168}}},
 "warnings": ["contrast \"7 vs rest\": side a has 12 cells; the normal approximation is rough, read the p-values of this side as a ranking"],
 "diagnostics": {"test": "wilcoxon", "tie_correct": true, "logfc_method": "seurat",
                 "p_adjust": "bh",
                 "p_adjust_rule": "Benjamini-Hochberg over all 20300 genes of the store; untested genes count as p = 1",
                 "p_caveat": "p-values treat every cell as an independent sample, and the clusters were defined from the same data. Use them to rank genes, not as evidence for a population-level effect.",
                 "genes_in_store": 20300, "groupby": "leiden", "min_pct": 0.08, "min_logfc": 0.25,
                 "only_pos": true, "write_all": false, "max_cells_per_group": null,
                 "zero_fraction": 0.87, "p_underflow": 12,
                 "downsampled": {"0 vs rest": {"a": [812, 500], "b": [6168, 500]}},
                 "table_tsv": "/abs/path/06_markers.tsv", "table_csv": "/abs/path/06_markers.csv"}}
```

- `counts`: `cells` (in the store), `groups` (distinct labels of `groupby`), `contrasts`, `rows` (written, all
  contrasts), `genes_tested` and `significant` (`p_adj < 0.05`) per contrast, `cells_per_group` (before
  downsampling), `contrast_cells` (after downsampling).
- `warnings` (a person reads them as written): a side under 20 cells; a side with 90 % or more of the cells of
  the contrast; every downsampled side; a contrast with no tested gene; `--write-all` rows count when above 1e6.
- `diagnostics`: as in the example. `p_adjust` is `bh` or `holm`; `p_adjust_rule` names it in words;
  `p_caveat` is the fixed text above (the UI shows it from here); `p_underflow` = rows with `p = 0`;
  `downsampled` only has contrasts where it happened, each side `[from, to]`; `table_tsv`/`table_csv` absolute.

## 5. Workflow: the `Markers` model (`schema.py`) and the stage (`commands.py`)

Fields of `Markers` (one `P(...)` each, `flag` is the CLI flag; `guide` is shown in the UI; `recommend` labels as
for the other fields). Model is `extra="forbid"` like the others.

| field | type | default | flag | recommend (status, rule) |
|---|---|---|---|---|
| `groupby` | `str` | `"leiden"` | `--groupby` | `default`, the cluster ids |
| `contrasts` | `list[Contrast]` | `[]` | `--contrast` (one per item) | `none`; `[]` = every cluster against the rest |
| `test` | `Literal["wilcoxon","mast","pseudobulk"]` | `"wilcoxon"` | `--test` | `default`, rank-sum, tie-corrected; `mast` and `pseudobulk` run in R (section 10) |
| `sample` | `str \| None` | `None` | `--sample` | `none`, required for `pseudobulk` (422 without it); pseudobulk only |
| `min_cells` | `int >= 1` | `10` | `--min-cells` | `default`, pseudobulk only: a (sample, side) profile with fewer cells is dropped |
| `design` | `Literal["auto","group","sample+group"]` | `"auto"` | `--design` | `default`, pseudobulk only (section 10) |
| `tie_correct` | `bool` | `True` | `--tie-correct` | `studio-default`, R `wilcox.test` behaviour; `False` = scanpy default |
| `logfc_method` | `Literal["seurat","scanpy"]` | `"seurat"` | `--logfc-method` | `default`, Seurat `avg_log2FC` |
| `min_logfc` | `float >= 0` | `0.25` | `--min-logfc` | `default`, Seurat `logfc.threshold` |
| `min_pct` | `float in [0,1]` | `0.08` | `--min-pct` | `studio-default`, between Seurat 0.1 and the original analysis 0.05 |
| `only_pos` | `bool` | `True` | `--only-pos` | `studio-default`, positive markers only (Seurat `only.pos` is false; a contrast "a vs b" then lists only genes higher in a) |
| `max_cells_per_group` | `int >= 1 \| None` | `None` | `--max-cells-per-group` | `none` |
| `p_adjust` | `Literal["bh","holm"]` | `"bh"` | `--p-adjust` | `studio-default`, BH |
| `write_all` | `bool` | `False` | `--write-all` | `none` |

`Contrast`: `{a: list[str], b: list[str] | "rest"}`. Ids are strings; an integer is accepted and converted
(`"0"`). `a` is non-empty, `b` is a non-empty list or the string `"rest"`, no id on both sides, no duplicates
in a side: 422 from `PUT /api/workflow/params`. In workflow files:

```yaml
markers:
  contrasts:
    - {a: ["0", "1"], b: ["2"]}
    - {a: ["3"], b: rest}
```

Command building (`commands.py`), exact:

- `contrasts` gives one `--contrast "<a joined by ,>:<b joined by , | rest>"` per item, labels escaped as in
  section 1. `[]` gives none. This needs a list case in `_flags`.
- A `bool` field with default `True` that is switched off is emitted as `--tie-correct false` / `--only-pos false`;
  `True` is skipped as the default always is. `write_all` is a bare flag when true.
- `Stage("markers", [tool, "-i", store["cluster"], "-o", store["markers"], *flags, "--seed", seed, "-p", threads],
  output=store["markers"], copy_from=None, extra_outputs=[<06_markers.csv>])`. No `cp`, no `rm -rf` of a store.
- The decisions.json path rule strips `.tsv` as it strips `.zarr` (`06_markers.cellMarkers.decisions.json`).
- The run hash and the cache use the generic rules (design section 8). The cache entry holds the TSV, the CSV
  and the decisions.json; a hit symlinks them like a store. `threads` is not in the hash.
- The hash must include the contrast list exactly as given (order matters: it is the row order).
- `POST /api/phases/markers/run` checks the contrasts against the groups of the cluster store before starting:
  a group that does not exist in `groupby`, or one on both sides, is **422** with
  `{"detail": "contrast 2 (...): group '17' does not exist in 'leiden' (have: 0 to 12)"}`. The tool is not started.
  A stale phase (design section 8) is shown, not dropped.
- The exported script has the `cellMarkers` line and no copy step. `test_workflow.py` drift test compares the
  fields, flags and defaults of this table with `cellMarkers --help`.

Guide texts, to be written in these words (UI shows them; keep them accurate):

- `p_adjust`: "BH controls the false discovery rate and assumes independence or positive dependence between genes.
  Holm controls the family-wise error rate under any dependence and is never less powerful than Bonferroni.
  Either way the correction runs over all genes of the store, and cells are not independent samples and the
  clusters were defined from the same data, so these p-values are inflated: use them to rank genes."
- `min_pct`: "A gene is tested only if detected in at least this fraction of the cells of one side."
- `min_logfc`: "A gene is tested only if its log2 fold change is at least this large (with only_pos, only in the
  positive direction)."
- `only_pos`: "On: only genes higher in side a are tested and listed, so 'a vs b' shows markers of a. Off: genes
  higher in b are listed too (negative log2fc)."
- `tie_correct`: "On: tie-corrected variance with continuity correction, as R. Off: scanpy's default."
- `logfc_method`: "seurat: log2 of mean expression in the original scale plus 1, difference of the two sides.
  scanpy: log2 ratio of the exponentiated means."
- `contrasts`: "Each contrast compares a set of clusters with another set or with all other cells. Empty: every
  cluster against the rest."
- `max_cells_per_group`: "Each side of a contrast is downsampled to at most this many cells (seeded)."
- `write_all`: "Also write the genes that were not tested, for the volcano. The file grows to clusters x genes rows."

## 6. HTTP (`GET`, JSON unless noted; errors are `{detail}`)

Common: **404** `"no markers table yet: run markers first"` until `06_markers.tsv` exists for the current run;
**404** `"no contrast '<x>'; have: ..."` for an unknown `contrast`; **422** for a bad query value (names the
parameter). `contrast` is the exact `contrast` column string (URL-encoded); omitted, it means the first contrast
of the table. The table file is parsed once per (path, size, mtime), not per request.
Float values in JSON have at most 7 significant digits; missing is `null`; `p = 0` is `0`.

### `GET /api/data/markers/groups` (for the contrasts form; needs only the cluster store)

```json
{"groupby": "leiden", "n_cells": 6980, "groups": [{"id": "0", "n": 812}, {"id": "1", "n": 790}]}
```
`groups` in the order of the store's categories. 404 `"no cluster store: run cluster first"`.

### `GET /api/data/markers/table`

Query: `contrast`; `offset` (int >= 0, 0); `limit` (1 to 1000, 100); `sort` (one of `gene`, `n_a`, `n_b`,
`pct_a`, `pct_b`, `mean_a`, `mean_b`, `log2fc`, `z`, `p`, `p_adj`, `score`; default file order, which the UI asks for as `score` `desc`); `order` (`asc`|`desc`,
`desc` for the default order, otherwise `asc`); `q` (case-insensitive substring of `gene` or `gene_id`);
`direction` (`up`|`down`|`both`, `both`); `min_abs_log2fc` (float, 0); `max_p_adj` (float, 1; rows with a null
`p_adj` never pass it when it is given); `min_pct` (float, 0; `max(pct_a, pct_b) >=`); `tested` (`true`|`false`,
`true` = tested rows only; `false` = all rows in the file). Missing values sort last in either order.

```json
{"contrast": "0 vs rest", "contrasts": ["0 vs rest", "1 vs rest"],
 "p_adjust": "bh", "p_caveat": "p-values treat every cell ...",
 "total": 290, "offset": 0, "limit": 100,
 "rows": [{"contrast": "0 vs rest", "group_a": "0", "group_b": "rest", "gene": "Cd3e", "gene_id": "ENSMUSG00000032093",
           "n_a": 812, "n_b": 6168, "pct_a": 0.91, "pct_b": 0.12, "mean_a": 1.8, "mean_b": 0.2,
           "log2fc": 2.9, "z": 31.2, "p": 0.0, "p_adj": 0.0, "tested": true, "p_adj_method": "bh"}]}
```
`total` counts the rows after the filters (all contrasts are listed in `contrasts` even when empty). Row keys and
types are the section 2 columns (ints, floats, strings, `tested` as JSON boolean, `z`/`p`/`p_adj` null when untested, `score` null when not scored).

### `GET /api/data/markers/volcano`

Query: `contrast`. One entry per row of the contrast in the file (tested and, with `write_all`, untested), parallel
arrays, all of length `n`:

```json
{"contrast": "0 vs rest", "p_adjust": "bh", "min_logfc": 0.25, "n": 4120,
 "gene": ["Cd3e"], "gene_id": ["ENSMUSG00000032093"],
 "log2fc": [2.9], "neglog10_p_adj": [300.0], "z": [31.2], "tested": [true]}
```
`neglog10_p_adj = -log10(p_adj)` capped at 300 (so a `p_adj` of 0 is 300); 0 for untested rows; `z` is null for
untested rows. `min_logfc` and `p_adjust` echo the run so the plot can draw its threshold lines and name the method.

### `GET /api/data/markers/dotplot`

Query: `top` (int 1 to 20, default 5) **or** `genes` (comma-separated `gene_id`s; wins over `top`). With `top`: for
each contrast in order, the first `top` tested rows with `log2fc > 0` in file order (score, then `z`); a gene already picked is
skipped. Values are computed from `X` of the cluster store for the picked genes, for **every group of
`groupby`** (not only the contrast sides), on all cells (no downsampling):

```json
{"groupby": "leiden", "groups": ["0", "1"], "p_adjust": "bh",
 "genes": [{"gene": "Cd3e", "gene_id": "ENSMUSG00000032093", "contrast": "0 vs rest"}],
 "mean": [[1.8, 0.2]], "pct": [[0.91, 0.12]]}
```
`mean[g][k]` and `pct[g][k]` are for gene `g`, group `k` (mean of `X` over the group's cells; fraction with
`X > 0`). `contrast` is null for genes given by `genes`. 422 for an unknown `gene_id`.

### `GET /api/data/markers/decisions`

The generic route: the decisions.json of the last run (section 4).


### `GET /api/data/markers/engines`

`{"rscript": "<abs path>"|null, "r": "4.5.3"|null, "mast": "1.36.0"|null, "edger": "4.10.7"|null}`; all null when no
usable `Rscript` is found (never 409). The UI disables `mast` and `pseudobulk` from it. A run with a missing engine
answers 409 with the texts of section 10.

### `GET /api/export/markers`

Query: `fmt` (`tsv`|`csv`, `tsv`); `contrast` (omitted = the whole table). Streams the file as written, or only the
header plus the rows of that contrast (all of them, no filter, same row order). `Content-Disposition: attachment;
filename="markers.tsv"` or `markers_<contrast slug>.csv` (non-alphanumerics become `_`);
`Content-Type: text/tab-separated-values; charset=utf-8` or `text/csv; charset=utf-8`. 404 as above.

## 7. Mock and UI (stage 3)

The mock (`ui/mock`) implements the routes of section 6 with the same keys and types on a fixture of about 6
groups and 300 genes (with untested rows, a `p = 0` row, a `holm` variant switchable by the `p_adjust` parameter
of the mock state), its `schema` fixture is regenerated from `gen_schema.py` and `test_shapes.py` compares shapes
against the real server. The screen shows the p-value caveat (`p_caveat`) above the table and next to the
`p_adjust` choice, and names `p_adjust` in the volcano title and the table header (`p_adj (BH)`).

## 7b. As built (integration)

- The store is not changed, but `anndata` 0.7.0 `AnnData::open` rewrites `layers/zarr.json` (same bytes, new mtime).
- Seed per contrast is `seed ^ (idx + 1) * phi`, so downsampling is deterministic per contrast and order.
- `GET /api/data/markers/table`: `tested` defaults to false, which returns all rows. Contrast labels are `a+b vs c`.
- `GET /api/data/markers/dotplot`: `mean` and `pct` are `[gene][group]`; `genes=` works without a table.
- `GET /api/export/markers`: whole-file names are `markers.tsv` and `markers.csv`.
- Every markers route answers 409 without a cluster store.
- `src/cellTools/ui/mock/tests/test_shapes.py::test_real_markers` compares the mock with the real server on martzloff.
- Stages 5 and 6: R comes from `CELLMARKERS_RSCRIPT` of the server process, else `Rscript` on `PATH`; the probe
  (`R.version.string`, MAST, edgeR versions) is cached per path for 60 s. The runtime estimate of the UI is
  `RUNTIME_MODEL` in `lib/markers.js`, with the coefficients of the Calibration paragraph of section 10.

## 8. Open design questions (stages 4 to 6), recommendation and cost

**Stage 4, groups beyond clusters.** The store has no sample or condition column.

1. *Where does the metadata come from?* (a) A TSV `barcode<TAB>col1<TAB>col2...` given by a path field of the
   Markers model (`metadata`), as `cellRNA --hvg-batch-file` is given: about 0.5 day. (b) Uploaded from the
   browser into the output directory and then (a): a route and a file picker, about 1 more day. (c) Read from
   the input: 10x `h5` has none, so no. **Recommend (a) now, (b) if users cannot reach server paths.** The file
   is fingerprinted (size and sha256) into the run hash; changing it makes the phase stale.
2. *Phase-local or workflow-wide?* Phase-local (`Markers.metadata`) costs nothing; workflow-wide (`Settings`)
   is right only if a second phase (batch, integration) reads it, and moving it later means a saved-file
   migration. **Recommend phase-local.**
3. *Validation.* The first column is the barcode and must match the store's `obs_names` exactly (including the
   `-1` suffix). **Recommend: refuse when any store cell is missing from the file** (names the first 5), ignore
   extra rows with a warning, empty cells make a cell `NA` for that column and drop it from that grouping with a
   counted warning. Read every column as text, so only categorical use exists; columns with more than 100
   distinct values are not offered for `groupby` (warned).
4. *How `groupby` and contrasts use it.* `groupby` takes `leiden` or a metadata column; the ids of a contrast
   are labels of that column. The CLI gains `--metadata FILE`; the tool merges on barcode. Missing from the
   contract of stages 1 to 3: a column named like an obs column is an error.
5. *Within-cluster contrasts* ("Ret1 against Ret2 inside cluster 3", the usual question): add an optional
   `within: {column, ids}` per contrast (CLI `A:B@column=id1,id2`). About 0.5 day more in the tool, one more row
   in the form. **Recommend including it**; without it users filter by hand.

**Stage 5, pseudobulk.** Needs `layers/counts` in the cluster store (to check on martzloff) and a sample column
from stage 4. Sum counts per (sample, group side), drop profiles under `min_cells` (10), a design `~ group`
(conditions differ between samples) or `~ sample + group` (the same samples on both sides, cluster against rest).

| | assumes | cost | risk |
|---|---|---|---|
| (a) Wilcoxon or permutation test on pseudobulk log-CPM | at least 4 samples per side for a two-sided p below 0.05 (3 against 3 cannot get below 0.1) | about 1 day, Rust | low power, no covariates |
| (b) negative-binomial quasi-likelihood GLM in Rust (edgeR-like: TMM, trended dispersion, empirical Bayes, QL F-test) | at least 3 samples per side | 5 to 8 days plus validation against edgeR | subtle deviations from edgeR; heavy |
| (c) subprocess to R `edgeR` (QL F-test; `limma-voom` as alternative) | at least 3 samples per side | about 1.5 days on top of the MAST subprocess of stage 6 (shared export, runner and R check) | R and Bioconductor needed, not in the image |

All refuse with a clear message under 3 samples on either side: `pseudobulk needs at least 3 samples per side
(a: 2, b: 3)`. `p_adjust` applies to all, over the tested genes' contrast. **Recommend (c)**, built after stage 6
so it reuses the runner; (a) is the weak fallback only worth building if R can never be installed.

**Stage 6, MAST.**

1. *Who runs R?* (a) The Rust tool exports the subset, runs `Rscript`, and reads the result back, so one binary
   writes the table and the decisions.json: about 1 day. (b) The Python wrapper does it: needs a zarr reader in
   the wrapper and splits the decisions between two programs: about 1.5 days. **Recommend (a).**
2. *R on deep19.* Checked at the start of the stage (`Rscript`, `MAST`, `SingleCellExperiment`); if absent, a named
   conda env `cellmarkers-r` under `~/miniforge3/envs` (`bioconductor-mast`): 10 to 20 minutes, a few GB. The
   container image has no R: the phase answers 409 `"mast needs R with MAST; not available in this image"`.
   I will ask before any change to the Containerfile.
3. *Runtime estimate in the UI.* (a) A static model, `seconds = c x genes_tested x cells`, calibrated on
   martzloff and shown as an estimate: about 0.5 day. (b) A live probe, MAST on 50 genes of the actual contrast,
   extrapolated: accurate, costs a few seconds and a button, about 1 day. **Recommend (a) first.**

## 9. Stage 4 contract: metadata groups and `within` (decided 2026-12-16)

The user chose a path field (no upload). This section wins over sections 1 to 8 where they differ. New keys and
columns only; nothing from stages 1 to 3 is renamed.

**Metadata file.** TSV, UTF-8, one header row, first column = barcode, every other column one metadata column;
all values read as text. Barcodes match the store's `obs_names` exactly (including `-1`). Rules (tool exit 2
unless stated; the backend repeats the checks and answers 422 on `PUT /api/workflow/params`, 409 on run):

1. A store cell missing from the file: error naming the first 5 barcodes and the count.
2. Rows of the file not in the store: ignored, one warning with the count.
3. Empty value: the cell is `NA` for that column and is left out of any grouping or `within` selection by that
   column; one warning per column with the count of such cells (only when the column is used).
4. Duplicate barcode, duplicate header name, empty header name, a header equal to an obs column of the store
   (e.g. `leiden`, `n_genes`): error naming it.
5. A column with more than 100 distinct values (NA excluded) cannot be used as `groupby` or `within`: error when
   asked for it; the groups route marks it `usable: false`.

**Tool (`cellMarkers-rs`).**

- `--metadata FILE` (path, default none). `--groupby COL` may now name an obs column or a metadata column
  (metadata wins nothing: a clash is rule 4). Without `--metadata` behaviour is exactly stages 1 to 3.
- `--contrast A:B@COL=ID1,ID2` (suffix optional): `COL` is an obs or metadata column, `ID...` are values of `COL`.
  The contrast runs on the cells whose `COL` is in the ids; `rest` then means the other groups inside that
  subset (sides and `rest` are labels of `--groupby`). Escaping: `,`, `:`, `\`, `@` and `=` inside a label or
  column name take a backslash. `--help` states the rule with the example
  `--contrast Ret1:Ret2@leiden=3,4` (groupby `condition`). Empty ids, an unknown column or id: exit 2 with the
  contrast named. After the subset is taken, both sides must still be non-empty.
- `06_markers.tsv`/`.csv` get one new LAST column `within` (str, empty without a subset), e.g. `leiden=3+4`
  (ids joined by `+`). The `contrast` column becomes `<a> vs <b> in <column>=<ids joined by +>` with a subset,
  e.g. `Ret1 vs Ret2 in leiden=3`; unchanged otherwise.
- `decisions.json` `diagnostics.metadata` = `{"path": abs, "rows": n, "columns": [names], "na": {"col": n}}`
  (absent without `--metadata`); `diagnostics.groupby` as before. `counts.cells_per_group` counts the labels of
  `--groupby`; `contrast_cells` counts after subset and downsampling. Warnings as section 4 plus those above.
- Wrapper `cellMarkers` passes the new flags through. Tests: the wrapper tests of `tests/test_cellmarkers_cli.py`
  with a small synthetic store plus metadata file (sample, condition; one NA; one extra row), and a scanpy
  cross-check of one `within` contrast (subset the store, run scanpy rank_genes_groups).

**Model and workflow.**

| change | detail |
|---|---|
| `Markers.metadata` | `str \| None`, default `None`, flag `--metadata`, `recommend` `none`. A path as given by the user; resolved to absolute in the command. Missing file or unreadable: 422 on PUT |
| `Markers.groupby` | now `"leiden"` or a metadata column name |
| `Contrast.within` | `{column: str, ids: list[str]} \| None`, default `None`; ids non-empty, no duplicates, ids converted to strings. YAML `within: {column: leiden, ids: ["3"]}` |
| run hash | includes sha256 and size of the metadata file (like other file parameters such as `hvg_batch_file`: reuse that mechanism); changing the file marks the phase stale |
| `_check_contrasts` | needs the group labels of the chosen `groupby`: from the cluster store `obs` for `leiden`, else from the metadata file (python `csv`, no pandas needed). Checks: ids exist, the rules above (missing store cells, 100 distinct), `within` column and ids exist |

**HTTP.**

- `GET /api/data/markers/groups?groupby=<col>` (default: the `groupby` of the stored params, else `leiden`). The
  existing keys stay. New keys: `groupby`, `columns` = `[{"name": "leiden", "source": "store"|"metadata",
  "n_distinct": 13, "na": 0, "usable": true, "reason": null}]` (the `leiden` entry always first; metadata entries
  in file order; `reason` explains `usable: false`), `metadata` = `{"path", "rows", "extra_rows", "missing_cells"}`
  or `null`, `warnings` = list of strings (extra rows, NA). Missing store cells in the file: 422 with the
  rule 1 message. The groups of the chosen column are in the existing groups list (`id`, `n`).
- `GET /api/data/markers/dotplot` and `volcano`: groups come from the stored `groupby` (metadata merged by
  barcode); the existing shapes stay.
- `GET /api/data/markers/table`: `contrast` filter by the new label string; unchanged otherwise.
- Export: same files; the new `within` column is last.

**Mock and UI.** The mock accepts any `metadata` path except one containing `missing` (422) and then offers
columns `sample` (3 values: `S1`, `S2`, `S3`) and `condition` (2 values) next to `leiden`; contrast tables and
volcano use the labels of the chosen column and the `in <col>=<ids>` label rule. The form gets a path field for
`metadata` (plain text input plus a "Check" that reloads the groups), a `groupby` select (`usable` columns only,
the others disabled with the reason as title), group chips from the chosen column, and per contrast an optional
"Only inside" row: column select plus id multi-select. Contrast cards show the same label as the table.

Tests per part: tool (above); backend `tests/test_cellstudio_markers_server.py` (validation errors, groups route
with metadata, stale on file change, `within` through the real chain on a synthetic metadata file made from the
store barcodes); frontend node unit tests for the label and form logic plus the mock scenario.

## 10. Stages 5 and 6 contract: MAST and pseudobulk edgeR through R (decided 2026-12-16)

Both tests run an R script in a subprocess of `cellMarkers-rs`. This section wins over sections 1 to 9 where they
differ. Without R or the package nothing else changes; `wilcoxon` stays the default and its output stays
byte-identical.

**Tool flags (new).**

| flag | detail |
|---|---|
| `--test` | `wilcoxon` (default), `mast`, `pseudobulk` |
| `--rscript PATH` | env `CELLMARKERS_RSCRIPT`, else `Rscript` on `PATH`. Tests use `/scratch/local/nano/home/miniforge3/envs/cellmarkers-r/bin/Rscript` (R 4.5.3, MAST 1.36.0, edgeR 4.10.7, SingleCellExperiment, Matrix) |
| `--sample COL` | pseudobulk only, required: obs or metadata column (at most 100 distinct values) that gives the sample of each cell |
| `--min-cells N` | pseudobulk, default 10: a (sample, side) profile with fewer cells is dropped |
| `--design` | pseudobulk: `auto` (default), `group`, `sample+group`. `auto` = `sample+group` when every kept sample has cells on both sides, else `group` |

R scripts are in the repo (`rust/src/r/mast.R`, `rust/src/r/pseudobulk.R`), embedded with `include_str!` and written
to a private temporary directory per run (deleted at exit). R is called as `Rscript --vanilla script.R <args>`; the
tool exports MTX plus TSV files into that directory and reads one result TSV back. stderr of R is kept and shown
in the error when R fails (exit 1). `--threads` is passed on: MAST sets `options(mc.cores)`, which `zlm` (`parallel = TRUE`) uses to fork; pseudobulk ignores it (edgeR runs single-process).

**Missing R.** `Rscript` not found, or the package not installed: tool exit 2, message exactly
`mast needs R with MAST; not available in this image` or `pseudobulk needs R with edgeR; not available in this image`.
Check before any heavy work (a 2 s `Rscript -e` probe).

**Genes tested.** Same gene set as wilcoxon: `min_pct`, `min_logfc` and `only_pos` filter per contrast from the
cell-level statistics, exactly as before. `log2fc`, `pct_a`, `pct_b` stay the cell-level values (Seurat
`avg_log2FC` rule) for all tests, so tables are comparable. Only `p` (and so `p_adj`, `p_adjust`, `m` = all genes of
the store, untested genes p = 1) and the statistic column change source. `--max-cells-per-group` applies before
everything, as now. Rows and columns of the TSV are unchanged (`within` last); the statistic column keeps its
name, its meaning per test: wilcoxon the rank-sum z; mast and pseudobulk the \|z\| equivalent of p, signed so that it follows
`log2fc` (section 2).

**MAST (`mast`).** Input: log-normalised `X` of the cells of the contrast and the tested genes. Model as the
design doc section 9: hurdle, `~ group + cdr` (cellular detection rate, scaled), p from the hurdle likelihood-ratio
test on the group coefficient (2 d.f.). Genes where the fit did not converge get p = 1 and are counted.
`decisions.json` `diagnostics.test` = `{"name": "mast", "r": "4.5.3", "package": "MAST", "version": "1.36.0",
"model": "~group+cdr", "failed_genes": n, "rule": "<one-line rule string>"}`.

**Pseudobulk (`pseudobulk`).** Input: `layers/counts` (error exit 2 if absent: `pseudobulk needs layers/counts;
the store has none`). Sum raw counts per (sample, side) over the cells of the contrast, all store genes of the
tested set. Drop profiles under `min_cells`. Then edgeR: `calcNormFactors`, `estimateDisp`, `glmQLFit`,
`glmQLFTest` on the group coefficient; design `~group` or `~sample+group`. p = QL F-test p. Refuse with exit 2
when either side has fewer than 3 kept samples: `pseudobulk needs at least 3 samples per side (a: 2, b: 3)`
(contrast name prefixed as for other contrast errors). `decisions.json` `diagnostics.test` as for MAST
(`"name": "pseudobulk"`, `"package": "edgeR"`) plus `"sample": col`, `"design": "~sample+group"`, `"min_cells"`,
and per contrast `{"samples_a": n, "samples_b": n, "dropped": [{"sample","side","cells"}]}` under
`diagnostics.pseudobulk`. The standing p-value caveat (design doc section 6) is replaced by
`diagnostics.p_caveat` = "p-values from sample-level pseudobulk counts" (`rules` stays `{}`, section 4).

**Model (`schema.py`).** `Markers.test: Literal["wilcoxon", "mast", "pseudobulk"]`; new fields `sample: str | None`
(`--sample`), `min_cells: int = 10` (`--min-cells`, ge 1), `design: Literal["auto","group","sample+group"] = "auto"`.
`sample`, `min_cells` and `design` are only relevant for pseudobulk; they are validated only then. `pseudobulk`
with `sample` empty: 422 on PUT. `rscript` is not a model field: the env var `CELLMARKERS_RSCRIPT` of the server
process is inherited by the tool. R versions are not in the run hash.

**HTTP.** Run: 409 with the missing-R messages above when the probe fails (the backend repeats the probe before
spawning, cached per Rscript path for 60 s), and with the tool's exit-2 text for data refusals (same path as the
other contrast errors). New `GET /api/data/markers/engines` -> `{"rscript": "<abs path>"|null, "r": "4.5.3"|null,
"mast": "1.36.0"|null, "edger": "4.10.7"|null}` (never 409). The groups route already lists metadata columns for
the `sample` select.

**Mock and UI.** The mock accepts all three tests; `engines` answers all available (a mock param
`?missing=mast` is not needed: the mock engines route answers available, and a contrast set whose side has fewer
than 3 samples with `pseudobulk` answers the same 409/422 text as the tool, so the UI path is testable). The
`test` select offers the three tests; an option is disabled with the reason as title when `engines` says it is
missing. `sample`, `min_cells`, `design` show only for `pseudobulk`, `sample` as a select of the usable columns.
Next to the Run button a runtime estimate for `mast` and `pseudobulk`: `~ 4 min` style, from a static model in
`lib/markers.js` (`RUNTIME_MODEL`: seconds = `fixed + per_gene_cell * tested_genes * cells / threads` for mast;
pseudobulk `fixed + per_profile * genes`), calibrated on martzloff by the tool agent (table below). The p-value
note above the table changes with the test (wilcoxon: existing text; mast: same independence caveat; pseudobulk:
"samples are the replicates").

**Calibration (martzloff, 6980 cells, 15 leiden clusters at resolution 0.4, `--threads 4`, `--groupby leiden`, run on
deep19 with load 1-min/5-min before and after each run; the store from cellQC-rna, cellRNA, cellNeighbors k=14,
cellCluster; the first batch of the same six runs differed by up to 1.5 s, 23.3 s vs 21.8 s for mast `1 vs rest`).**

| test | run | cells | tested genes | profiles | wall s | max RSS MB | load before/after |
|---|---|---|---|---|---|---|---|
| mast | 0 vs rest, downsample 200/side | 400 | 563 | | 20.8 | 815 | 7.9/10.2 to 6.6/9.8 |
| mast | 0 vs rest, downsample 1000/side | 2000 | 494 | | 28.1 | 815 | 6.6/9.8 to 6.1/9.4 |
| mast | 1 vs rest, downsample 300/side | 600 | 529 | | 21.8 | 816 | 6.1/9.4 to 5.7/9.0 |
| pseudobulk | 0 vs rest | 6980 | 485 | 8 | 4.9 | 610 | 5.7/9.0 to 5.5/9.0 |
| pseudobulk | 5 vs rest | 6980 | 1516 | 8 | 5.7 | 609 | 5.5/9.0 to 7.9/9.4 |
| pseudobulk | 0 vs rest, min_pct 0, min_logfc 0 | 6980 | 5619 | 8 | 7.0 | 611 | 7.9/9.4 to 13.7/10.6 |

Fits (least squares, these six points): mast `seconds = 18.66 + 3.823e-5 * tested * cells / threads` (residuals under 0.1 s);
pseudobulk `seconds = 4.89 + 4.846e-5 * tested * profiles` with 8 profiles (residuals under 0.3 s). `RUNTIME_MODEL`
uses these; re-calibrate on a quieter box if the coefficients drive a visible estimate.

Validation on martzloff (`0 vs rest`, `--max-cells-per-group 400`): MAST and Wilcoxon top 50 by z share 46 genes;
MAST against full-cell Wilcoxon shares 45.

**Validation.** Tool tests (skipped when `CELLMARKERS_RSCRIPT` or `Rscript` has no MAST/edgeR): MAST p-values of one
small contrast against the same R code run by hand outside the tool (relative difference under 1e-6); pseudobulk
against a hand-written edgeR script on the same sums; the refusal text; the missing-R message (point `--rscript`
at a nonexistent path); `wilcoxon` output unchanged (existing tests).
