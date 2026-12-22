# cellStudio user guide

cellStudio is a local web app for working through an RNA analysis phase by phase: per-cell QC, features
(HVG and PCA), optional doublet removal, neighbour graph, a UMAP for display, and Leiden clustering. It is
written for people who already know single-cell analysis and want to see what each choice does before
committing to it.

To run it in a container, see [docs/cellstudio/container.md](container.md).

## What it is and is not

cellStudio is a front end to the command-line tools, not a separate implementation. Each phase builds the
command of one tool (`cellQC-rna`, `cellRNA`, `cellDoublet-rna`, `cellNeighbors`, `cellCluster`; the UMAP
runs `python -m cellTools.ui.umap`), runs it as a subprocess and shows what it wrote. Two files reproduce
everything without the app: the saved workflow file (`workflow.yaml`) and the exported shell script.

It is not reactive. Editing a parameter changes nothing on screen until you press **Run**, which sends the
current parameters to the tool. Dragging a threshold line on a plot edits the form field, not the data.
The **Log** button next to **Run** shows the stdout and stderr of the last run of that phase, also after a page
reload or a server restart (saved as `<outdir>/logs/<phase>.log`). `--threads N` sets the threads per tool run.
The **verbosity** selector in the log bar sets how much the tools write to the log of the next run: `low` adds
nothing, `medium` (the default, `-v`) adds checkpoints such as counts kept and removed, thresholds and stage times,
`high` (`-vv`) adds all progress details. It changes the log only, never a result, and like `threads` it is not
saved in the shared workflow file.

It does not make decisions for you. It shows the cells, the scree, the graph size and the clustering
stability, and records which phases you locked and when.

## Install and start

```bash
pip install "cellTools[ui,umap]"
cellStudio --input filtered_feature_bc_matrix.h5 --outdir my_analysis
```

`--input` also resumes a saved `atac` or `multiome` outdir: the modality comes from its `workflow.yaml`.

The multiome modality takes a 10x multiome `.h5`, an RNA `.h5ad`, or a `cellMuData` `.h5mu` (modalities `rna` and `atac`) as `--input`.
With an `.h5ad`, set `atac_counts.store` to the ATAC count matrix (a Zarr store) of the same cells, or leave it empty to count the
fragments. With an `.h5mu` the store comes from the file. The counts phase fails when fewer than `atac_counts.min_overlap` (default
0.5) of the RNA barcodes are in the ATAC data. The fragments file is needed in every case, because ATAC QC reads it.

Or leave out `--input`: `cellStudio --outdir my_analysis` opens a landing screen. Pick the modality, give the
path of its input file on the server, press Start. A session runs one modality; restart cellStudio to change it.
(`--workflow` needs `--input`.)

The `ui` extra is the server, `umap` adds umap-learn for the UMAP phase, `mcp` adds `cellStudio-mcp`, the
MCP server that lets an agent operate a running cellStudio (see [mcp.md](mcp.md)). The Rust tools
(`cellQC-rna`, `cellRNA`, ...) must be on `PATH` or found as described in the README ("Build").

Flags, as printed by `cellStudio --help`:

| Flag | Meaning |
|---|---|
| `--input INPUT` | input file of the RNA workflow, a 10x `filtered_feature_bc_matrix.h5`. Without it the app opens a landing screen where you pick the modality and the input file |
| `--outdir OUTDIR` | directory for the stage outputs and `workflow.yaml` (required) |
| `--workflow WORKFLOW` | saved workflow file to start from (default: `<outdir>/workflow.yaml` if present) |
| `--port PORT` | port (default 8765) |
| `--host HOST` | bind address (default `127.0.0.1`, loopback only) |
| `--no-browser` | do not open a browser tab |
| `--cache-size GB` | limit of the result cache in GB (default 10, 0 = off); see [cache.md](cache.md) |

The page is at `http://127.0.0.1:8765/`. Reopening the same `--outdir` resumes where you left off: the
workflow is autosaved to `<outdir>/workflow.yaml` after every state change.

For a mouse sample set `qc.mt_prefix` to `mt-` (the default `MT-` is human and case-sensitive). With the
wrong prefix every cell has 0% mitochondrial reads.

## The phases, in order

The sidebar lists the phases. Each has a status: `open` (editable), `locked` (read-only, its output feeds
what follows) or `stale` (see "Lock, reopen, stale").

![QC phase](img/02-qc.png)

**Input.** Fingerprints the input file (see below). Not required to run, but it is what lets a colleague
check they start from the same data.

**QC** (`cellQC-rna`). Histograms of UMIs, genes, % mito and complexity per cell, a UMI-vs-genes scatter,
and a Before/After toggle. Nothing is removed here: cells failing a gate get `pass_qc` = false and the
next phase drops them. Decide the gates here: `min_genes`, `max_pct_mt`, and optionally `max_genes`,
`min_counts`, `max_counts`, `min_complexity`, `min_pct_mt`. The counts of cells failing each gate are
shown; a cell can fail several. In nuclei `pct_mt` is near zero, so the mito gate does little.
To separate cells from empty droplets in a raw matrix, run `cellQC-rna --min-counts droplet` on the command line
(see `docs/benchmarks/qc_thresholds.md`); the QC screen itself takes numbers and `auto` only.

![Features phase](img/04-features.png)

**Features** (`cellRNA`). Gene filter, normalisation, highly variable genes, scaling and PCA, with the
scree plot (variance explained per PC, JackStraw p-values when computed). Decide here how many PCs the
graph uses: drag the line on the scree, or choose `auto-asymptote`/`auto-elbow`/`auto-jackstraw` (these
need `select_pcs` to have computed the count). `use_pcs` is stored on this phase but is passed to
`cellNeighbors` as `--n-dims`. `X_pca` keeps all `n_pcs` columns.

**Doublets** (`cellDoublet-rna`, optional). Off by default; tick "use" to include it. Shows the simulated
score histogram and the threshold. When enabled it removes the flagged cells before the graph is built.
When there is no valley between the two score modes, `threshold = auto` flags the top
`expected_doublet_rate` fraction and says so; check that this rate fits your loading.

![Graph phase](img/05-graph.png)

**Graph** (`cellNeighbors`). kNN graph on the PCs chosen in Features. Shows cells, k, PCs used and method.
Decide `n_neighbors` (default 15), `method` (`exact` or `hnsw`) and `weights`.

**UMAP** (display only). A 2-D layout coloured by QC metrics or cluster. Nothing downstream reads it, so it
never blocks clustering. Only cells that passed QC (and doublet removal, when used) are in the embedding. The
layout engine is the `umap.engine` field. `umapx` (default) is a Rust implementation that needs the `umapx`
binary next to the other tools (`CELLTOOLS_BIN_DIR` or `PATH`; the container image has it). It lays out the
graph of the graph phase (`precomputed_knn` is implied, so the graph's `n_neighbors` must be at least UMAP's
minus one), starts without import or compile time, and gives the same layout for the same seed whatever the
thread count. A Run takes 4-7 s, and its layouts differ from umap-learn's no more than two seeds do
([measurements](../benchmarks/umap.md#which-engine)). `umap-learn` (needs the `umap` extra) begins a new
process on every Run, spends about 10 s importing and compiling its numba functions, and a Run takes 34-40 s.
Its advanced option `precomputed_knn` (off by default) feeds it the graph of the graph phase instead of its own
neighbour search; that saves about 15 s of each Run and changes the layout no more than a different seed does
([measurements](../benchmarks/umap.md#precomputed-knn-with-umap-learn)).

![Cluster phase](img/07-cluster.png)

**Cluster** (`cellCluster`). Leiden clustering. Decide `resolution`, `restarts`, `min_cluster_size`
(smaller clusters are merged) and `unweighted`. The Explore button and criterion table are described below.

## Parameters, help and recommendation labels

Every field has a `?` icon with a one- or two-sentence explanation taken from the schema
(`src/cellTools/workflow/schema.py`). Fields behind "Show advanced" are rarely changed.

Some fields carry a label that says how a recommended value is obtained and how well that is backed. The
labels are deliberately conservative: in the benchmarks most `auto` rules did not beat the plain defaults.

| Label | Meaning | Fields and evidence |
|---|---|---|
| tool default | The tool's own default is this rule. | Doublet `threshold`, `sim_ratio`, `n_neighbors`, `n_pcs`, see [doublets](../benchmarks/doublets.md#auto-rules). `threshold = auto` falls back to the expected-rate cut when the score histogram has no valley (common on brain nuclei and SHARE-seq sets). |
| available, not the default | An `auto` or option that exists but the benchmarks did not justify making the default. | `qc.min_genes = auto` (MAD lower bound on log1p `n_genes`). `features.use_pcs = auto-asymptote` (needs `select_pcs`, which is on by default and only stores the suggestion and the scree plot, without changing the embedding): chose 11-20 of 50 PCs and agreed with labels equal or slightly worse than 50 PCs (ARI -0.014, -0.031, -0.053 on three labelled sets), see [scrna_pcs_hvg_auto](../benchmarks/scrna_pcs_hvg_auto.md). `graph.n_neighbors = auto`: neutral on Leiden ARI, consistently worse on neighbourhood purity, often slower, see [neighbors_k_auto](../benchmarks/neighbors_k_auto.md). |
| shows stability only, not a recommendation | A diagnostic. | `cluster.resolution = auto`: the finest grid resolution whose seeded runs agree (mean pairwise ARI >= 0.9). It did not beat resolution 1.0 against cell types (worse on SHARE-seq brain, equal on skin, slightly better on BMMC with a different resolution per seed; 2.5-5.6x the runtime), and reproducibility under reseeding says little about which resolution matches cell types. See [cluster_resolution_auto](../benchmarks/cluster_resolution_auto.md). |
| no data-derived rule | There is no automatic choice to offer. | `qc.max_pct_mt` (numeric only; near zero in nuclei). `features.n_hvg`: the best count differs per dataset and no defensible rule was found, and run time grows steeply with it. |
| suggested by a rule that is not validated | `auto` exists (MAD bound on the log1p metric) but was not checked against labels. | `qc.max_genes`, `qc.min_counts`, `qc.max_counts`. |

Fields without a label are plain settings. A label is not a verdict on your data: a number that is
"not the default" may still be the right one for your sample.

## `auto` and resolved values

`auto` stays `auto` in the parameters. The number the tool chose is shown next to it and kept in
`runs[phase].resolved` in the workflow file, read from the tool's `decisions.json` after the run.

To reproduce a run by hand, copy the resolved number back as a literal.

An `auto` is re-derived when something it depends on changes: an upstream parameter, the seed or the
input. Editing a later phase never re-derives it. This works through a hash of each phase's parameters,
the seed, the input fingerprint (or path, if none was taken) and the hashes of the phases upstream. A phase
is "current" when its last run has the same hash; otherwise the sidebar shows "run needed".

Cross-phase case: `cellNeighbors` reports `use_pcs` (the `--n-dims auto-*` choice) in the graph phase.

## Fingerprinting the input

The Input step computes the sha256 and byte size of the input file and stores them in the workflow. After
that, runs depend on the file's contents rather than its path, and the app checks that the file still
matches (`input_ok`); a run is refused if it is missing or differs. A colleague loading your workflow with
their own copy of the file gets an `InputMismatchError` if the contents differ. Without a fingerprint
nothing is checked and the path is part of the run hash instead.

## Lock, reopen, stale

When you are satisfied with a phase, **Lock** it. A phase can be locked only after a run with its current
parameters, and only when every earlier active phase is locked. A locked phase is read-only: editing it
returns a 409 and a run is refused.

Why: downstream choices are only meaningful for fixed upstream ones. A `resolution` picked on a graph that
was then rebuilt with another k, or a PC count read off a scree that a different QC gate changed, no longer
means what you decided. Do not tune upstream parameters while deciding downstream ones.

**Reopen** unlocks a phase. Locked phases that depend on it become **stale**: they were computed from
different input. Run the stale phase again, then lock it. Reopening is recorded in the decision log, so the
saved file shows the path taken.

![A stale phase after reopening](img/08-stale.png)

Dependencies: `qc` -> `features` -> `doublets` (if enabled) -> `graph` -> `umap` and `cluster`. UMAP and
cluster both read the graph; UMAP is display only and does not have to be locked for clustering.
Doublets, when switched off, is skipped and does not have to be locked.

Changing `seed` (a setting, editable at any time) changes every run hash, so all phases show "run
needed" even if locked.

## Explore

On the Cluster phase, **Explore resolutions** runs `cellCluster --mode sweep` over
`explore.cluster.resolution_min/max/step` (default 0.2 to 2.0, step 0.2). It runs on a copy of the graph
store at `<outdir>/explore/cluster_sweep.zarr` and never changes the analysis or the stores of the phases.
It needs the graph phase to have run.

On the QC phase, **Show removed cells on a UMAP** lays out ALL cells (not only those that pass) and colours them by
what the gates do: passes, the one gate that removes the cell, or several. It answers whether a threshold cuts a real
population or only debris. It runs `cellQC-rna` with every gate off, `cellRNA` with 30 PCs and umap-learn under
`<outdir>/explore/` and never changes the analysis. umap-learn starts a new process (about 10 s of import, numba
compiling, then the fit: about a minute, longer on a busy machine); the job can be cancelled. The layout depends on
the input and the seed only. Dragging a gate recolours the cells at once; after you press Run on QC the server
colours the same layout by the new thresholds. The card warns when the input or seed changed since the layout was made.

The criterion table lists clusters, modularity and, where the tool reports it, the mean pairwise ARI between
seeded runs at each resolution. Stability is a diagnostic: it shows how reproducible a clustering is, not
which resolution matches cell types. The "use" buttons next to the table rows put that resolution into the form; you still press Run.

## Markers

The Markers phase (after Cluster) finds genes that differ between clusters. The contrasts editor sets the
comparisons: by default every cluster against the rest. A contrast takes side a and side b, where side b is
"rest" or a set of clusters; a cluster cannot be on both sides. A contrast that names a cluster that no longer
exists is kept, marked, and blocks Run until you remove it.

Metadata: a TSV file with the barcode in the first column and one column per grouping (sample, condition). Type its
path and press Check; the file is read and its columns appear in groupby. Groupby picks the column that defines the
groups; a column with more than 100 values cannot group, and the menu says why. "Only inside" on a contrast limits
both sides to the cells that have one of the chosen values in another column, and the label shows it as
`a vs b in column=value`. Contrasts whose side is small get one notice, not one warning each.

The table shows one row per gene per contrast, with the fraction of cells that detect the gene on each side,
mean expression, log2 fold-change, z, p and p_adj. The p_adj column names its method (Benjamini-Hochberg or Holm).
Read the caveat above the table: the p-values treat every cell as an independent sample, and the clusters came
from the same data. Rank genes by p_adj together with the fold-change; do not read p_adj as proof of a difference.
The volcano plot and dot plot draw the same numbers. Click a point in the volcano to filter the table to that gene.
Export writes the run or one contrast as TSV or CSV.

The tests (wilcoxon, mast, pseudobulk), every parameter, the score and the output columns are described in
[markers.md](markers.md).

## The saved file

`workflow.yaml` (or `.json`; **Save .yaml** / **Save .json** download it) contains the parameters of every
phase, settings (input path, fingerprint, output directory, seed), explore settings, the status of each
phase, the run records (parameter hash, output path, time, resolved values), the decision log (`set`, `run`,
`lock`, `reopen`, `fingerprint`) and a `tool_versions` field. `threads` is machine-specific and is left
out. Format version is 2; other versions are refused. The file also has a `modality` field (`rna`, `atac` or `multiome`). A file without it loads as `rna`.

To load it on another machine:

```bash
cellStudio --input /their/path/filtered_feature_bc_matrix.h5 --outdir their_analysis --workflow workflow.yaml
```

`--input` and `--outdir` replace the saved paths. If the file carries a fingerprint and the new input
differs, loading fails with `InputMismatchError` ("contents differ from the fingerprint saved in ..."). The
**Load** button in the app does the same. Its dialog has two ways in: "file from this computer" reads a `.yaml` or
`.json` workflow from your computer (up to 256 KiB; the server never needs to see its path), or "path on the server" takes a path
on the machine that runs the server. The input and output paths stay as they are unless you fill them in, and
so does the local `threads`. Runs whose store is missing in the output directory are dropped and the phase
shows as stale.

The file records runs and lock states, not the data. The stores are not part of it: if you copy only the
file, the phases show as run and locked but the Zarr stores are not there. Copy the output directory
as well, or re-run from the start in a fresh directory (reopen the first phase).

## Documents in the app

Every `?` link that names a document (for example "docs/benchmarks/neighbors_k_auto.md" or the README row of
a tool) opens it in a side panel. The panel shows the Markdown rendered, follows links between the served
documents (README, `docs/cellstudio`, `docs/benchmarks`, `docs/doublet_tools.md`), has a back button, and
closes with `Esc`. Ctrl/Cmd-click or "open raw" shows the file itself in a new tab. A link to anything else
shows as plain text. It works in a source checkout, an installed wheel and the container image.

## Cancel and the log

**Cancel job** in the header, or `Ctrl+.` (`Cmd+.`), stops the running job from any screen. The run bar at the
bottom of every screen shows the running (or last) job; its log follows new output only while you are at its bottom,
and **Hide log** collapses the bar to one status line. The bar stays open or closed for the session.

## The exported script

**Export script** (`GET /api/export/script`) gives a bash script (`set -euo pipefail`, `mkdir -p` of the
output directory) with one command per active phase, in order. Only flags whose value differs from the
default are written, plus `--seed` and `-p`. `auto` is written as `auto`. The graph, cluster and UMAP
stages first `cp -r` the previous store, so each phase keeps its own.

Run it into an empty output directory: `cp -r` onto a store that already exists copies into it instead
of replacing it. The UMAP command runs `cellTools.ui.umap` with a Python that the script picks itself: the first
of `$CELLTOOLS_PYTHON`, the active pixi env, the active venv (`uv run` sets `VIRTUAL_ENV`), the interpreter of the app
that exported the script, the active conda env and `python3` that can `import cellTools`. That Python needs the `umap`
extra. `-p` defaults to 16 in the app and in every tool.

## Files on disk

Under `--outdir`:

| Path | Phase |
|---|---|
| `workflow.yaml` | autosave of the workflow |
| `01_qc.zarr`, `01_qc.tsv` | QC: counts of every cell plus `pass_qc`; per-barcode metrics |
| `02_features.zarr` (+ `.pca_stats.tsv`) | Features: filtered cells, HVG, PCA |
| `03_doublets.zarr`, `03_doublets.doublets.zarr`, `03_doublets.doublet_scores.tsv`, `03_doublets.doublet_hist.tsv` | Doublets (when enabled): kept cells, removed cells, scores, histogram |
| `04_graph.zarr` | Graph: copy of the previous store plus the graph |
| `04_umap.zarr` | UMAP: copy of the graph store plus the layout |
| `05_cluster.zarr` | Cluster: copy of the graph store plus labels |
| `explore/cluster_sweep.zarr` | Explore sweep |
| `explore/qc_all.zarr`, `qc_all.tsv`, `qc_view.zarr`, `qc_view.json` | Explore layout of all cells on the QC screen (the json marks it done) |
| `<store stem>.<tool>.decisions.json` | per tool, e.g. `04_graph.cellNeighbors.decisions.json` |

The `decisions.json` sidecars hold what the tool resolved (`resolved`, `rules`), counts, warnings
and diagnostics, and are what the app reads. UMAP has no sidecar. The stores are AnnData Zarr and open with
anndata or scanpy; the downstream `cell*` commands read them as usual.

### decisions.json

Each Rust tool writes `<store stem>.<tool>.decisions.json` beside its output store (a trailing `.zarr` is
the extension), also when run from the command line. For example, `cellQC-rna` on the PBMC 10k sample with
`min_genes = auto` and the other gates at their defaults:

```json
{"schema": 1, "tool": "cellQC-rna", "version": "0.0.0", "phase": "qc",
 "resolved": {"min_genes": 633.4653619588},
 "rules": {"min_genes": "MAD lower bound (3 x 1.4826 x MAD) on log1p n_genes"},
 "counts": {"cells_in": 11769, "cells_pass": 10872, "failed_by": {"min_genes": 620, "max_pct_mt": 722}},
 "warnings": [],
 "diagnostics": {"thresholds": {"min_genes": 633.4653619588, "max_genes": null, "min_counts": null,
   "max_counts": null, "min_complexity": null, "min_pct_mt": null, "max_pct_mt": 20.0}, "mt_genes": 13}}
```

- `resolved`: only the values that were `auto` on the command line, keyed by the workflow field name, numbers
  as numbers. `rules`: the same keys, one line each on how the value was derived.
- `counts`: cell (and gene) counts for display, for example `cells_in`, `cells_pass`, `failed_by` (cells
  failing each gate; a cell can fail several), `hvg`, `flagged`, `clusters`.
- `warnings`: messages for a person, shown as they are.
- `diagnostics`: small per-tool data, for example the applied QC thresholds, the PC counts of each rule, the
  doublet threshold rule, or the rows of the cluster criterion table. Large arrays go to a TSV or the store.

### HTTP API

The browser and the MCP server ([mcp.md](mcp.md)) use the same JSON API under `/api/`. The running server
documents every endpoint with its request and response shapes at `/api/docs` (OpenAPI UI) and
`/api/openapi.json`. Errors are `{"detail": "..."}`; 409 means the app refuses the action (a locked phase, a
running job, an upstream phase that has not run, a changed input), 422 an invalid value. Only one job runs at
a time, and the workflow autosaves to `<outdir>/workflow.yaml` after every change.

### The cache

`<outdir>/cache/` keeps every result you computed, one directory per phase and parameter set. The files in
the table above are symbolic links into it, so a result costs no extra disk while it is shown. If you copy
or archive `--outdir`, follow the links (`cp -rL`, `rsync -L`, `tar -h`), or press **Clear cache** on the Input screen first:
that turns the links back into plain files. See [cache.md](cache.md).

## Limits

- RNA only (10x `.h5`, Gene Expression).
- UMAP engines: umap-learn and umapx (`umap.engine`).
- Local only. No authentication. It binds to loopback by default. Do not expose it beyond loopback: anyone
  who can reach the port can run commands and read files as you. Another `--host` prints a warning.
- One job at a time (also for an agent working through the MCP server: it has the same rights as the UI).
- Doublet removal is optional, and when enabled it drops cells. It has no review step: you see the score
  histogram and the threshold, not the individual calls.
- No annotation or integration yet. Markers need the markers backend; see the Markers section for what the table shows.

## Troubleshooting

- **A warning that no gene matches `--mt-prefix`**: the prefix is wrong for the species (`MT-` human, `mt-`
  mouse, case-sensitive). The decisions file warns, the app shows it, and every cell has 0% mito. Change
  `qc.mt_prefix` and run QC again.
- **Port in use**: another process (or another cellStudio) holds the port. Start with `--port` set to a free
  one.
- **"cellStudio needs the ui extra"**: install `cellTools[ui]` (and `umap` for the UMAP phase).
- **409 "a job is running; wait for it or cancel it"**: one job at a time. Wait for it or cancel it.
  Parameter edits, lock and reopen are refused while a job runs.
- **409 "phase 'X' is locked; reopen it first"**: reopen it (later locked phases become stale).
- **409 "run 'X' before 'Y'"**: an upstream phase has no run yet.
- **409 "lock 'X' before 'Y'"** or **"run 'Y' with its current parameters before locking it"**: lock in order,
  and run after the last edit.
- **409 "phase 'X' is switched off"**: tick "use" on Doublets first.
- **409 "input '...' is missing or differs from its fingerprint"**: the file moved or changed. Restore it, or
  start a new analysis.
- **409 on Load, "contents differ from the fingerprint"**: you loaded a workflow for a different input file.
- **"wrote no decisions.json: resolved values unknown"** on a phase run with an older build: the tool
  predates the sidecar; the run is recorded, but `auto` values are not shown.
- **422 on a parameter**: the value does not fit the field's type; the message names the field.
- **Run failed**: the run bar shows the command and its stderr. The same command works in a shell (Export
  script).
