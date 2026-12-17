# cellStudio: modalities (design)

Status: decided (card #61). #62 (the seam) is built; #63 to #65 follow. Out of scope: #66 (other multiome input
formats), #67 (ATAC tiles).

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
    39 components. Leiden gives 22 clusters on the notebook run; this run's cluster count is in the verification notes.
    These numbers are not tuned to the reference.
- #65: multiome profile: one 10x `.h5` (Gene Expression + Peaks) plus the fragments file; RNA and ATAC branches, WNN,
  graph, cluster.

## 5. Decisions

1. Profiles are data plus builders, not subclasses of `Workflow` with overridden methods; the lock logic is written once.
2. The RNA code moved, it did not change. `Workflow()` with no argument is an RNA workflow, so existing callers and tests keep working.
3. No alias or shim for the old `PHASES`, `STORES`, `TOOLS` names: callers were migrated.
