# cellStudio: modalities (design)

Status: decided (card #61). #62 (the seam) is built; #63 to #66 follow. Out of scope: #67 (ATAC tiles).

## 1. The need

cellStudio only analyses RNA. ATAC and multiome (10x style) are done with the CLI tools and a notebook
(`docs/tutorials/brain10k_multiome.ipynb`). The user picks `rna`, `atac` or `multiome` on a landing screen and gets
that modality's app. One cellStudio, one modality per session.

## 2. The profile seam (#62)

`cellTools.workflow.profile.Profile` holds what differs per modality: phases and order, the dependency graph,
the parameter model of each phase, the tool and the store of each phase, the optional phases, and the command
builders (`build`, `build_explore`, `build_qc_view`). A modality is a module under `cellTools.workflow.modalities`
that defines a `Workflow` subclass (one field per phase) and calls `register(profile, workflow_cls)`.

`Workflow` (state.py) keeps what is shared: settings, explore, status, runs, decisions, lock/reopen/stale, run
hashes, save and load. It reads phases, deps and optional phases from `self.profile`.
Shared parameter models (`Graph`, `Umap`, `Cluster`, `Settings`) stay in `schema.py`. The RNA models (`QC`,
`Features`, `Doublets`, `Markers`, `Contrast`) moved to `modalities/rna.py`, with the RNA stores, tools and builders.

Server, cache and the exported script reach phases, tools and stores through `wf.profile`, never through module
constants. `schema_info` returns `modality`.

## 3. The `modality` discriminator

`workflow.yaml` has `modality: rna|atac|multiome`. `Workflow(...)` builds the subclass named by `modality`; no
argument is `rna`. `Workflow.loads` dispatches on the same field. A file without the field loads as `rna`.
An unknown value is a `ValueError` that lists the known modalities. One schema for all modalities: a later
modality (protein, spatial) only registers a new profile.

## 4. Later steps

- #63 (built): `cellStudio --outdir DIR` without `--input` starts with no workflow (`Session.workflow` is None). `GET /api/session` lists the
  modalities from the registry; `POST /api/session {modality, input}` creates the workflow once (409 on a second call, 422 on a bad
  pick). Every other `/api/*` route answers 409 until then. The frontend shows `landing.js` while `session.modality` is null.
  `make_workflow` moved to `ui/server/core.py` and takes `modality`. One outdir holds one modality: a saved file of another one is a 409.
- #64 (built): ATAC profile, peaks first. Phases: counts, qc, features (spectral), doublets, graph, umap, cluster.
  Each profile declares its titles, blurbs and the plot data views it serves (`Profile.views`). `/api/data/<phase>/<name>`
  answers 404 for a view the modality does not have, so an ATAC session never reaches RNA-only readers. Decisions
  are served for every phase.
  - Counts: peaks, chrom sizes and barcodes paths; run writes the peak-by-cell store and no decisions.json.
  - QC: `qc/metrics` (n_fragments, nucleosome_ratio, FRiP, TSS_enrichment, pass_qc per cell; a metric absent from
    the table is absent from the view). Gate lines use `resolved.min_fragments` and `resolved.min_tsse`. The
    fragment-length histogram is `decisions.json` `diagnostics.fragment_length_hist` (101 bins of 10 bp, the last
    bin holds 1000 bp and up), written by cellQC-atac-rs. Nothing is removed at QC.
  - Features: spectral scree from `decisions.json` `diagnostics.eigenvalues`; kept components are `counts.n_components`.
  - Doublets, UMAP reuse the RNA screens; Graph uses the RNA screen with spectral copy; Cluster shows the facts
    from `07_cluster.cellCluster.decisions.json` (no sweep).
  - `cellCountMatrix-atac` writes no decisions.json. Its status is read from the run record only.
  - Deviation: `docs/tutorials/brain10k_reference.tsv` (10215 cells, 19 clusters, eigenvalues .18056...) comes from
    another pipeline. The brain10k run here gives 10261 cells x 130074 peaks, 9716 pass QC, 50000 spectral features,
    39 components. Leiden gives 22 clusters (21 on the 9682 cells left after doublet removal, in the app and in the headless export).
    These numbers are not tuned to the reference.
- #65 (built): multiome profile. Input: one 10x `.h5` (Gene Expression + Peaks) as `settings.input`; the fragments file,
  peaks BED and chrom sizes are `atac_counts` parameters. One workflow, 17 phases in three groups (the rail shows them):
  - RNA branch `rna_qc, rna_features, rna_doublets (optional), rna_graph, rna_umap, rna_cluster`: the RNA profile's models and tools.
  - ATAC branch `atac_counts, atac_qc, atac_features, atac_doublets (optional), atac_graph, atac_umap, atac_cluster`: the ATAC
    profile's models and tools. ATAC rows are the barcodes of the RNA matrix (`--barcodes`).
  - Joint `doublets (optional, cellDoublet-multiome), wnn, umap, cluster`: WNN joins the two branch embeddings on the cells both
    branches keep; the joint UMAP and Leiden (`wnn_leiden`) run on the WNN graph.
  - Phase dependencies are a DAG. Lock, reopen and stale follow it: reopening `rna_features` makes `wnn`, `umap` and `cluster`
    stale and leaves the ATAC branch locked (checked in the live app and in `tests/test_multiome.py`). `wnn` needs both branches locked.
  - Branch graphs, UMAPs and clusters are computed on the cells that branch keeps. WNN and the joint phases use the cells both
    branches keep (and, when the joint doublet call is on, only its kept cells), so branch screens and joint screens can show different cell counts.
  - Fragment file hash: the multi-GB fragments file is hashed once per path, mtime and size (`state._fingerprint_cached`); before
    that the state read hashed it on every request and the app hung.
  - brain10k, tool defaults, `atac_qc.tss_gtf` set to the GENCODE GTF: RNA 10045 cells after QC (31 clusters), ATAC 9716 pass QC,
    WNN on 9509 cells, 29 `wnn_leiden` clusters. These equal the tool-chain notebook outputs. `brain10k_reference.tsv` (26 clusters)
    comes from another pipeline. Without `tss_gtf` the TSS gate is off: 9979 ATAC cells pass and WNN gives 9763 cells, 28 clusters.
  - Cluster counts can differ by one between runs. The PCA, and so the graph, depends on `--threads`; Leiden depends on `--seed`. On brain10k the RNA branch gives 31 clusters with 16 threads and 30 with 4 threads (seed 0; the app and the exported script agree). With 16 threads, seeds 1 to 5 give 32.
- #66 (built): multiome input beyond one 10x `.h5`. `settings.input` is a 10x `.h5`, an RNA `.h5ad`, or a `cellMuData` `.h5mu`
  (modalities `rna` and `atac`). `python3 -m cellTools.pairing` (`src/cellTools/pairing.py`) runs before the stages that need it:
  - `whitelist` writes the ATAC cell whitelist (`atac/00_gex_barcodes.txt`): the RNA barcodes, or with an ATAC store the barcodes
    both modalities hold. It fails when fewer than `atac_counts.min_overlap` (default 0.5) of the RNA barcodes are in the ATAC
    data, and names the usual cause (a `-1` suffix on one side only).
  - `atac_counts.store`: an ATAC Zarr store from an earlier run. `import-store` copies it, keeping the whitelist rows in RNA order,
    instead of counting the fragments. `.h5mu` input: `split-h5mu` writes `prep/rna.h5ad` and `prep/atac.zarr` (skipped when they
    are newer than the `.h5mu`); the RNA branch reads the first, the counts phase imports the second. An `.h5mu` plus a store is an error.
  - The fragments file stays a required `atac_counts` parameter in every mode: ATAC QC reads it.
  - A Zarr directory parameter hashes its file names and sizes (`state._file_state`).
  - RNA and ATAC from separate runs (the #10 paired case) are the `.h5ad` + store combination; the overlap check is the pairing step.

## 5. Decisions

1. Profiles are data plus builders, not subclasses of `Workflow` with overridden methods; the lock logic is written once.
2. The RNA code moved, it did not change. `Workflow()` with no argument is an RNA workflow, so existing callers and tests keep working.
3. No alias or shim for the old `PHASES`, `STORES`, `TOOLS` names: callers were migrated.
