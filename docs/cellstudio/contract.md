# cellStudio: shared contract

cellStudio is the local web app (command `cellStudio`) for exploring RNA QC and analysis parameters
phase by phase. This file is the contract the parallel work packages build against. Change it only
through the maintainer; every package reads it. The model it sits on is `cellTools.workflow`
(`src/cellTools/workflow/`: schema, state, command builder), already on master.

> **Status: implemented.** Sections 1 to 5 are the original contract; section 6 lists where the
> code differs from them. When the two disagree, section 6 and the code win. For users, see
> `guide.md`.

## Principles

- The CLI stays the main entry point. cellStudio only builds commands (`cellTools.workflow.build`),
  runs them, and shows what they produced. A saved workflow file plus the exported shell script
  reproduces everything headless.
- Not reactive: the user edits parameters and presses **Run**; nothing recomputes on its own.
- Phases are locked as the analysis advances (`Workflow.lock/reopen`); a phase locks only after a
  run with its current parameters. Exploring (sweeps) never changes the analysis.
- `auto` stays `auto` in the parameters; the number a tool chose is shown next to it and kept in
  `runs[phase].resolved`. An auto is re-derived when something upstream changes (run hash).
- Local only: binds `127.0.0.1`, no auth, no data transfer. Another `--host` prints a warning.
- One modality per session (`rna`, `atac`, `multiome`), set by `modality` in the saved file (default `rna`); see `modalities_design.md`. The phases below are the RNA ones; the ATAC phases (counts, qc, features, doublets, graph, umap, cluster) and the multiome phases (`rna_*`, `atac_*`, `doublets`, `wnn`, `umap`, `cluster`) are in `modalities_design.md`. UMAP: `umap.engine` is `umapx` (default, Rust binary) or `umap-learn`.

## 1. decisions.json (written by the Rust tools)

Each tool writes `<store stem>.<tool>.decisions.json` beside its output store (a trailing `.zarr`
is the extension): `04_graph.cellNeighbors.decisions.json`. Always written (cost is negligible),
via `celltools_graph::decisions::Decisions` (`rust/src/decisions.rs`, already on master).

```json
{"schema": 1, "tool": "cellQC-rna", "version": "0.0.0", "phase": "qc",
 "resolved": {"min_genes": 851.6},
 "rules": {"min_genes": "MAD lower bound (3 x 1.4826 x MAD) on log1p n_genes"},
 "counts": {"cells_in": 7022, "cells_pass": 6701, "failed_by": {"min_genes": 321, "max_pct_mt": 12}},
 "warnings": ["no gene matches --mt-prefix 'MT-'"],
 "diagnostics": {}}
```

- `resolved` has only values that were `auto` on the command line, keyed by the **workflow field
  name** (`schema.py`), numbers as numbers. `rules`: same keys, one line each.
- A cross-phase field is reported by the tool that resolves it: `cellNeighbors` reports `use_pcs`
  (the `--n-dims auto-*` choice) in phase `graph`.
- `warnings` are shown to the user as they are: write them for a person.

Per tool (keys inside `counts` / `diagnostics`; add more if useful, never rename these):

| tool (phase) | resolved | counts | diagnostics |
|---|---|---|---|
| cellQC-rna (qc) | `min_genes`, `max_genes`, `min_counts`, `max_counts` when `auto` | `cells_in`, `cells_pass`, `failed_by` {gate name: cells failing it; a cell can fail several} | `thresholds` {every gate as the number applied, null if off}, `mt_genes` (number of genes matching the prefix) |
| cellRNA (features) | none | `cells_in`, `genes_in`, `genes_kept`, `hvg` | `n_pcs`, `n_pcs_elbow`, `n_pcs_asymptote`, `n_pcs_jackstraw` (null if not computed), `pca_stats_tsv` (path) |
| cellDoublet-rna (doublets) | `threshold`, `sim_ratio`, `n_neighbors`, `n_pcs` when auto | `cells_in`, `flagged` | `threshold_rule` ("valley" or "expected-rate fallback"), `expected_rate`, `scores_tsv`, `hist_tsv` |
| cellNeighbors (graph) | `n_neighbors` when `auto`, `use_pcs` when `--n-dims auto-*` | `cells` | `k`, `n_dims`, `method` |
| cellCluster (cluster) | `resolution` when `auto` | `cells`, `clusters` | `modularity`, `criterion`: list of rows {`resolution`, `clusters`, `mean_pairwise_ari`, `modularity`} for `auto` and for `--mode sweep` |

## 2. New cellQC-rna gates

`cellQC-rna` gets the gates the workflow schema already names (they are `pending` there until
this lands; the package that adds them removes `pending=True` in `schema.py` and in
`tests/test_workflow.py` nothing else changes, because that test checks flags against `--help`):

| flag | gate (cell passes if) | auto |
|---|---|---|
| `--min-genes` (exists) | n_genes >= v | MAD lower bound on log1p |
| `--max-genes` | n_genes <= v | MAD upper bound: median + 3 x 1.4826 x MAD of log1p |
| `--min-counts` | total_counts >= v | MAD lower bound on log1p |
| `--max-counts` | total_counts <= v | MAD upper bound on log1p |
| `--min-complexity` | log10(n_genes) / log10(total_counts) >= v | numeric only |
| `--min-pct-mt` | pct_mt >= v | numeric only |
| `--max-pct-mt` (exists) | pct_mt < v | numeric only |

New gates are off unless given; defaults of the existing ones do not change, so a run without the
new flags is byte-identical. The per-barcode TSV (`--table`) and the store get `complexity`
(`log10 n_genes / log10 total_counts`, 0 when total_counts <= 1) next to the other metrics. The
applied thresholds go to `uns/qc_*` (as today) and to decisions.json. Exit code 2 (no cell
passes) stays.

## 3. Backend API (`cellTools.ui`, FastAPI, JSON unless noted)

| Endpoint | Purpose |
|---|---|
| `GET /api/session` | `{modality: null\|name, outdir, modalities: [{name, label, summary, input_label, input_suffixes}]}`. `modality` is null until the pick |
| `POST /api/session` | `{modality, input}`: starts the workflow once (the landing screen). 422 unknown modality, missing file or wrong suffix; 409 if a workflow exists already, or if `<outdir>/workflow.yaml` is of another modality. Returns the session info plus the workflow state |
| `GET /api/schema` | JSON schema of `Workflow` with the field metadata (`flag`, `guide`, `recommend.label`, `advanced`, `pending`), the phase order, `STATUS_LABELS` |
| `GET /api/examples` | The CELLxGENE multiome catalog (`cellTools/ui/server/cxg_catalog.json`; rebuild with `python -m cellTools.ui.server.examples --refresh`). Per dataset: `id`, `title`, `organism`, `tissue`, `disease`, `assay`, `cell_count`, `files` (`H5AD`, `ATAC_FRAGMENT`, `ATAC_INDEX`: `url`, `bytes`), `total_bytes`, `done_bytes`, `state` (`idle`, `downloading`, `peaks`, `ready`, `error`), `error`, `paths` (`rna`, `fragments`, `peaks`, `chrom_sizes`). Open before a session exists |
| `POST /api/examples/{id}/download` | Starts, in a thread, the download into `<outdir>/examples/<id>/` (`rna.h5ad`, `fragments.tsv.gz`, `fragments.tsv.gz.tbi`; an unfinished `.part` file is resumed) and then the peak calling: `chrom.sizes` from UCSC for the genome in `obs.reference_genome`, and `peaks/union.bed` from MACS3 per `obs.cell_type` through `cellPeakCall-atac` (needs `macs3` on PATH). A finished step is skipped on a retry. Returns the state; 404 unknown id. Open before a session exists |
| `GET /api/workflow` | state: parameters, `status`, `runs`, `decisions`, `is_current` per phase, `input_ok`, `cache` (`enabled`, `limit_bytes`, `entries`, `bytes`, `in_use_bytes`, `hit` per phase and `explore`) |
| `PUT /api/workflow/params` | `{phase, values}`; 409 if the phase is locked, 422 if a value is invalid |
| `POST /api/workflow/load` | `{path, input?, outdir?}` (a server-side file) **or** `{content, format: "yaml"\|"json", input?, outdir?}` (the text of a file picked in the browser). Exactly one of `path`/`content` (422 otherwise). 409 + message on `InputMismatchError`, 404 missing path, 413 content over 256 KiB, 422 bad format or unreadable file |
| `GET /docs/{rel}` | read-only whitelist of documents for the side panel: `README.md`, `doublet_tools.md`, `cellstudio/*.md`, `benchmarks/*.md`, `cellstudio/img/*.png`; anything else, including any traversal, is 404 |
| `GET /api/workflow/save?fmt=yaml\|json` | the shareable file (no threads) |
| `POST /api/input/fingerprint` | job; first step of an analysis |
| `POST /api/phases/{phase}/run` | job: runs the stage(s) of the phase with the current parameters; on success calls `mark_run` with the `resolved` of its decisions.json |
| `POST /api/phases/{phase}/lock`, `/reopen` | returns the new workflow state; 409 with the reason |
| `POST /api/phases/cluster/explore` | job: the diagnostic sweep (`build_explore`) |
| `POST /api/cache/clear` | returns the workflow state; replaces the visible symlinks by plain files and deletes the cache; 409 while a job runs |
| `POST /api/phases/qc/explore` | job (kind `explore`, phase `qc`): lays out ALL cells for the QC screen (`build_qc_view`: `cellQC-rna` with every gate off, `cellRNA --n-pcs 30`, umap-learn) under `<outdir>/explore/`; 409 before QC has run or when the input changed, 422 on missing settings. Never a run, never `mark_run` |
| `GET /api/jobs/{id}` | `{state: queued\|running\|done\|failed\|cancelled, exit, phase, started, finished}` |
| `GET /api/jobs/{id}/events` | server-sent events: `{"type":"log","line":"..."}` and `{"type":"state","state":...}` |
| `POST /api/jobs/{id}/cancel` | kills the process group |
| `GET /api/data/{phase}/{name}` | plot data (section 4) |
| `GET /api/export/script` | `text/x-shellscript` of the commands |

One job at a time (a second `run` returns 409). The workflow autosaves to `<outdir>/workflow.yaml`
after every state change. Until a workflow exists, every `/api/*` route except `/api/session` answers 409. The server starts from `cellStudio --outdir DIR [--input FILE
[--workflow FILE]] [--port N] [--host H] [--no-browser]` and serves the frontend from
`cellTools/ui/static/` at `/`. Every endpoint is an MCP tool candidate (`cellTools/ui/mcp`, `docs/cellstudio/mcp.md`): keep handlers thin and
put the logic in plain functions that take and return the workflow models.

## 4. Plot data

Small tables are JSON. Per-cell arrays use `application/x-cellstudio-columns` (gzip via
`Content-Encoding`): `u32` little-endian header length, a UTF-8 JSON header, then the data.

```json
{"n": 7022, "columns": [
  {"name": "total_counts", "dtype": "float32", "offset": 0},
  {"name": "cluster", "dtype": "uint16", "offset": 28088, "categories": ["0", "1", "2"]}]}
```

`offset` is in bytes from the start of the data, 4-byte aligned; dtypes `float32`, `uint16`,
`uint8`. Categorical columns are small integer codes with their names in `categories`.

| `GET /api/data/...` | content |
|---|---|
| `qc/cells` | columns: `total_counts`, `n_genes`, `pct_mt`, `complexity`, `pass_qc` (uint8) |
| `qc/umap` | columns: `x`, `y`, `removed_by` (uint8, categories `pass, min_genes, max_genes, min_counts, max_counts, min_complexity, min_pct_mt, max_pct_mt, several`), `total_counts`, `n_genes`, `pct_mt`, `complexity`. All cells, laid out once by the explore job and joined by barcode to the CURRENT `01_qc.tsv` and the applied `diagnostics.thresholds` of the QC decisions: a new QC run recolours without a new layout. 404 until the layout exists |
| `qc/decisions`, `features/decisions`, ... | the decisions.json of the phase's last run |
| `features/scree` | JSON rows from `pca_stats.tsv`: PC, variance ratio, elbow flag, JackStraw p |
| `doublets/scores` | columns `score`, `predicted` (uint8); `doublets/hist`: JSON bins |
| `cluster/sweep` | JSON rows of the criterion table (also in decisions.json) |
| `umap/embedding` | columns `x`, `y` (float32), `cluster` (uint16 + categories), optionally `total_counts`, `n_genes`, `pct_mt`, `pass_qc` |
| `markers/groups` | JSON: cluster labels with cell counts (the contrast picker) |
| `markers/table` | JSON rows of `06_markers.tsv`, filtered and paged by query (`contrast`, `sort`, `limit`, `offset`, `q`, thresholds, `tested`) |
| `markers/volcano` | JSON parallel arrays (`gene`, `gene_id`, `log2fc`, `neglog10_p_adj`, `z`, `tested`) for one contrast |
| `markers/dotplot` | JSON `genes`, `groups`, `mean` and `pct` as `[gene][group]` |
| `markers/engines` | JSON `{rscript, r, mast, edger}`, null when R or the package is missing (never 409) |

## 5. Work packages, branches and rules

| # | Branch | Owns | Reads |
|---|---|---|---|
| 1 | `feat/qc-gates` | `rust/src/qc_rna.rs` (and `rust/src/qc.rs` only if shared), cellQC-rna docs and tests; removes `pending` of the QC gates in `schema.py` | section 1 and 2 |
| 2 | `feat/decisions-json` | decisions.json in `rna.rs`, `neighbors_main.rs`, `cluster_main.rs`, `doublet_rna_main.rs` (not `qc_rna.rs`) | section 1 |
| 3 | `feat/cellstudio-backend` | `src/cellTools/ui/server/` (+ `cellStudio` entry point, `ui` extra in pyproject) | sections 3 and 4 |
| 4 | `feat/cellstudio-frontend` | `src/cellTools/ui/static/` and `src/cellTools/ui/mock/` | sections 3 and 4 |
| 5 | `feat/cellstudio-umap` | `src/cellTools/ui/umap.py` and its tests | `cellTools.workflow.schema.Umap` |

Rules for every package: work only in your own git worktree (not the master checkout); touch only
the files you own (ask in your final report if you need a change elsewhere); conventional commits
on your branch, no push, no merge (the maintainer merges); tests with the change; `ruff check`
clean (`uvx ruff check`); build Rust with `CARGO_TARGET_DIR=$TMPDIR/cargo-target-<package>`; read
data in place from `$HOME/bioinfo/scdeeptools/data/` (never copy it). Test data for RNA:
`data/martzloff/resources/raw_data/counts_EU056361/SCF-GFP_mouse_digest_cells/outs/filtered_feature_bc_matrix.h5`
(mouse, 7022 cells: pass `--mt-prefix mt-`). Final report: what changed, what is tested, what is
left, anything in this contract that was unclear or wrong.

## 6. As built: where the code differs from sections 1 to 5

**Phases and stores.** Phases are `qc, features, doublets (optional), graph, umap, cluster`. Stores:
`01_qc.zarr`, `02_features.zarr`, `03_doublets.zarr`, `04_graph.zarr`, `04_umap.zarr` (a copy of the
graph store; display only), `05_cluster.zarr` (a copy of the graph store). Locking and staleness
follow the dependency graph (`Workflow.ancestors`): cluster needs graph locked, not umap.
`features.use_pcs` (passed to `cellNeighbors` as `--n-dims`) replaces `graph.n_dims`. A saved file is
format 2 and has no `threads`.

**decisions.json.** As in section 1, plus: `cellRNA` writes `cells_kept`, `select_pcs`;
`cellNeighbors` `cells_without_embedding`, `weights`, `use_rep`; `cellCluster` criterion rows also
have `clusters_sd`, `min_pairwise_ari`, `chosen` (auto only); `cellDoublet-rna` resolves `threshold`
only for `--threshold auto` and reports `threshold_rule` as `valley`, `expected-rate fallback` or the
rule string of the other modes. `resolved` numbers are not rounded. A relative store path gives a
relative sidecar path. `pca_stats.tsv` is `<output>.pca_stats.tsv` (`02_features.zarr.pca_stats.tsv`),
not `<stem>.pca_stats.tsv`; the exact path is in `diagnostics.pca_stats_tsv`.
`--mode sweep --sweep-seeds N` (N >= 2) fills `mean_pairwise_ari` per resolution; Explore uses 5.
The umap stage writes no decisions.json by design.

**QC gates.** Exactly as in section 2. `complexity` is written to the store and the TSV; the TSV
columns are `total_counts, n_genes_by_counts, pct_counts_mt, complexity, pass_qc` and the backend maps
them to the names of section 4.

**API.** `GET /api/workflow` returns `{parameters: {phase: {...}}, settings, explore, status, runs,
decisions, is_current, active, input_ok, tool_decisions, warnings, tool_versions, running_job, qc_view}`
(`running_job` is a job id or null; `qc_view` is null until the all-cells layout exists, then `{finished, current}`, `current` false when the input or the seed changed since; kept in `explore/qc_view.json`, which is deleted when a layout run starts and written only on success). `GET /api/schema` returns `{schema, fields, phases,
status_labels, editable_settings}`. `PUT /api/workflow/params` takes `{phase, values}` for a phase,
`settings` (seed, threads, verbosity: `low`, `medium` or `high`) or `explore`. `POST /api/workflow/load` takes either a server-side `{path, input?,
outdir?}` or `{content, format, input?, outdir?}` (the browser's file picker sends the latter; both go through
`Workflow.loads`, so the fingerprint check, the 409/422 messages and the dropping of runs whose store is
missing are the same). The 256 KiB limit on `content` is checked after FastAPI has parsed the body, not at the
socket. Errors are `{detail}`. The interactive OpenAPI UI is at `/api/docs` (`/api/openapi.json`); `/docs/` is
the documentation. `/docs/` resolves a name from a fixed regex whitelist (`cellTools/ui/server/docs.py`), then
`resolve(strict)` and `relative_to(root)`, so symlinks out of the root are refused too. The root is
`cellTools/ui/server/_docs/` in a wheel (copied there by `setup.py` at build time, also in the container build)
and the checkout's `README.md` and `docs/` when run from source. `GET /api/dev/events` exists
only with `cellStudio --dev`. SSE responses send `Cache-Control: no-cache` and
`X-Accel-Buffering: no`. `qc/cells` is a 404 until QC has run. `umap/embedding` holds only the cells
that passed QC (x, y, cluster, total_counts, n_genes, pct_mt, pass_qc). Columns headers are padded
with spaces so the data starts 4-byte aligned.

**Reproducibility.** The input has a sha256 fingerprint (first step); run hashes use it instead of the
path. An `auto` is hashed as written, so it is re-derived exactly when something upstream changes.
Loading a file with a different input verifies the fingerprint (`InputMismatchError`, 409).

**Markers.** Built: phase `markers` after `cluster`, tool `cellMarkers` (`06_markers.tsv` plus `06_markers.csv`
and `06_markers.cellMarkers.decisions.json`). Contrasts are free sets of cluster labels; a contrast label is
`<a joined by +> vs <b joined by +, or rest>` (e.g. `0+1 vs 2`, `3 vs rest`) and is the `contrast` query value.
Defaults: min_pct 0.08, min_logfc 0.25, logfc_method seurat, tie-corrected Wilcoxon, only_pos true. `p_adjust`
bh or holm over all genes of the store (genes not tested count as p = 1). Run returns 409 without a cluster
store and 422 naming the contrast and group when a group is missing (`contrast 2 (...): group '17' does not
exist in 'leiden' (have: 0 to 12)`). Read endpoints are `GET /api/data/markers/{groups,table,volcano,dotplot}`
and `GET /api/export/markers?fmt=tsv|csv&contrast=`; the export file is `markers.tsv` or `markers.csv` (whole
file) and `markers_<slug>.tsv|csv` for one contrast. Choices the code makes where the plan is silent:
`tested` query default is all rows (`tested=false` means no filter); dotplot `genes=` works without a table
(the cluster store alone is enough, contrast null); the whole-file CSV is named `markers.csv`.
Built since the first version: the apply-recommended buttons and suggested-threshold overlay, the
all-cells UMAP in the QC phase, the result cache ([cache.md](cache.md)) and the MCP server
([mcp.md](mcp.md)). `tool_versions` holds the cellTools (and umap-learn) version of every run; the Rust tools have
no version of their own (crate 0.0.0), so cellTools stands for the tree they were built from.

**Cache.** Built (design and limits in [cache.md](cache.md)). Results are stored in `<outdir>/cache/` and
the stores in `<outdir>` are symlinks into it. A run with parameters and upstream state already computed
is a "cache hit": no tool runs, `mark_run` is still called with the cached `resolved`. The stores in
`<outdir>` are therefore links, not plain directories (section 1 and the "Files on disk" list assume
plain ones; the exported script still copies with `cp -r`). `GET /api/workflow` has a new `cache` key.

**Metadata.** `Markers.metadata` (`--metadata <abs path>`) and `Contrast.within` (`@COL=ID1+ID2` in `--contrast`,
escaped as section 9) are built. The metadata file's sha256 and size are in the run hash: a content change makes
the markers phase stale, a touch does not. `GET /api/data/markers/groups?groupby=` returns `groupby`, `n_cells`,
`groups`, `columns`, `metadata` (null or `{path, rows, extra_rows, missing_cells}`, `missing_cells` always 0 in a
reply) and `warnings`. PUT answers 422 for metadata rules 1, 4 and 5, run answers 409. `_Model` validates defaults,
so a YAML round trip keeps the hash.

**Markers tests.** `Markers.test` is `wilcoxon`, `mast` or `pseudobulk`; `sample`, `min_cells` and `design` apply to
`pseudobulk` only (422 when `sample` is empty). `mast` and `pseudobulk` run R through `cellMarkers-rs`; a missing R or
package answers 409 (`mast needs R with MAST; not available in this image`). See `markers_contract.md` section 10.
