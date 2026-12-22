"""The ATAC modality: parameter models, phases, stores and the command builder of the ATAC workflow.

Phases run in order ``counts`` -> ``qc`` -> ``features`` -> ``doublets`` (optional) -> ``graph`` -> ``umap`` /
``cluster``. The shared models (``Graph``, ``Umap``, ``Cluster``, ``Settings``) come from
``cellTools.workflow.schema``. Peaks are the features: there are no tiles.
"""
from __future__ import annotations

from pathlib import Path
from typing import Literal

from pydantic import Field

from cellTools.workflow import commands
from cellTools.workflow.commands import Stage, _flags, _paths, _verbose
from cellTools.workflow.profile import Profile, register
from cellTools.workflow.schema import Cluster, Graph, NumOrAuto, P, Umap, _Model
from cellTools.workflow.state import Workflow


class Counts(_Model):
    """Peak-by-cell count matrix (``cellCountMatrix-atac``). The inputs are paths, so no switch exists here."""

    peaks: str = P("", None, "Peak BED of the features (BED3+, 0-based half-open). Required.", file=True)
    chrom_sizes: str = P("", None, "Chromosome sizes, name<TAB>length. Required.", file=True)
    barcodes: str = P("", None, "Barcode whitelist, one per line (the cells of the RNA sample, say). "
                      "Empty = every barcode of the fragments file.", file=True)


class QC(_Model):
    """Per-cell gates. Nothing is removed here: cells failing a gate get ``pass_qc`` = false."""

    tss_gtf: str = P("", None, "Gene annotation GTF (.gz ok). Enables the TSS enrichment gate; empty = off.",
                     file=True)
    min_fragments: NumOrAuto = P(
        1000, "--min-fragments", "Keep cells with at least this many fragments. A low value keeps empty "
        "barcodes; 'auto' is a MAD lower bound.",
        recommend={"rule": "auto: MAD lower bound (k=3) on log1p n_fragments", "status": "opt-in",
                   "apply": "auto", "doc": "README cellQC-atac"})
    min_tsse: NumOrAuto = P(
        5, "--min-tsse", "Keep cells with TSS enrichment at least this. Needs the TSS GTF; off without it.",
        recommend={"rule": "auto: MAD lower bound (k=3) on log1p TSS_enrichment", "status": "opt-in",
                   "apply": "auto", "doc": "README cellQC-atac"})
    tss_feature: Literal["gene", "transcript"] = P("transcript", "--tss-feature",
                                                   "GTF record type used as TSS.")


class Features(_Model):
    """Spectral embedding on the peaks of the cells that pass QC (``cellSpectral-atac``)."""

    n_features: str = P(
        "50000", "--n-features", "Peaks for the embedding: a number, or auto[:F][,max=N] (detected in at least a "
        "fraction F of the passing cells).",
        recommend={"rule": "auto: peaks detected in >= 0.5% of passing cells, 10000 to 1000000",
                   "status": "default", "doc": "rust cellSpectral-atac --help"})
    n_comps: int = P(50, "--n-comps", "Spectral components kept (X_spectral width).")
    filter_quantile: float = P(0.005, "--filter-quantile", "Quantile filter on peak frequency.", advanced=True)


class Doublets(_Model):
    """Scrublet-style doublet detection (``cellDoublet-atac``). Optional; removes cells."""

    enabled: bool = P(False, None, "Run doublet detection and drop the flagged cells before the graph.")
    expected_doublet_rate: float = P(0.06, "--expected-doublet-rate",
                                     "Expected fraction of doublets among the scored cells.")
    threshold: str = P("auto", "--threshold", "auto, valley, expected, estimate, or a score between 0 and 1.")
    sim_ratio: str = P("auto", "--sim-ratio", "Simulated doublets per scored cell: a number, or auto.")
    n_neighbors: str = P("auto", "--n-neighbors", "Neighbours per observed cell: a number, or auto.")
    n_pcs: str = P("auto-ensemble", "--n-pcs", "LSI components for the kNN space: a number, auto-elbow, "
                   "auto-asymptote or auto-ensemble.")
    min_counts: int = P(1000, "--min-counts", "Cells with fewer counts are not scored.")


class AtacGraph(Graph):
    """Unweighted (binary) kNN connectivities, as snapatac2 builds them for the ATAC notebook."""

    weights: Literal["umap", "binary"] = P("binary", "--weights", "Edge weights of the graph.", cli_default="umap")


class AtacWorkflow(Workflow):
    modality: Literal["atac"] = "atac"
    counts: Counts = Field(default_factory=Counts)
    qc: QC = Field(default_factory=QC)
    features: Features = Field(default_factory=Features)
    doublets: Doublets = Field(default_factory=Doublets)
    graph: AtacGraph = Field(default_factory=AtacGraph)
    umap: Umap = Field(default_factory=Umap)
    cluster: Cluster = Field(default_factory=Cluster)


PHASES = ("counts", "qc", "features", "doublets", "graph", "umap", "cluster")
PHASE_MODELS = {"counts": Counts, "qc": QC, "features": Features, "doublets": Doublets, "graph": AtacGraph,
                "umap": Umap, "cluster": Cluster}
# What each phase reads. ``umap`` is display only: nothing depends on it, so it never blocks ``cluster``.
DEPS = {"counts": (), "qc": ("counts",), "features": ("qc",), "doublets": ("features",), "graph": ("doublets",),
        "umap": ("graph",), "cluster": ("graph",)}
TOOLS = {"counts": "cellCountMatrix-atac", "qc": "cellQC-atac", "features": "cellSpectral-atac",
         "doublets": "cellDoublet-atac", "graph": "cellNeighbors", "cluster": "cellCluster"}
TAKES_SEED = frozenset({"cellSpectral-atac", "cellDoublet-atac", "cellCluster"})
STORES = {"counts": "01_counts.zarr", "qc": "02_qc.zarr", "features": "03_features.zarr",
          "doublets": "04_doublets.zarr", "graph": "05_graph.zarr", "umap": "06_umap.zarr",
          "cluster": "07_cluster.zarr"}


def _umap_stage(wf: Workflow, store: dict[str, str]) -> Stage:
    """The umap module on a copy of the graph store (display only). ``store["knn_key"]``: the obsp key of the graph
    when it is not the cellNeighbors default (the WNN graph)."""
    s = wf.settings
    argv = [*commands.UMAP_MODULE, store["umap"], "-p", str(s.threads), "--seed", str(s.seed), "--rep", "X_spectral"]
    if "knn_key" in store:
        argv += ["--knn-key", store["knn_key"]]
    argv += _flags(wf, "umap")
    return Stage("umap", argv, store["umap"], copy_from=store["graph"])


def build_explore(wf: Workflow, phase: str) -> Stage:
    raise ValueError(f"no exploration is defined for phase {phase!r} of the ATAC workflow")


def build(wf: Workflow, phases: tuple[str, ...]) -> list[Stage]:
    """The stages for ``phases`` (the active ones with a CLI tool), in order."""
    s = wf.settings
    store, out = _paths(wf), Path(s.outdir)
    stages: list[Stage] = []
    for phase in phases:
        if phase == "umap" and wf.active(phase):
            stages.append(_umap_stage(wf, store))
            continue
        tool = TOOLS.get(phase)
        if tool is None or not wf.active(phase):
            continue  # doublets: switched off
        common = ["-p", str(s.threads)] + (["--seed", str(s.seed)] if tool in TAKES_SEED else []) + _verbose(wf)
        flags = _flags(wf, phase)
        if phase == "counts":
            argv = [tool, "-i", s.input, "-o", store["counts"], "--chrom-sizes", wf.counts.chrom_sizes,
                    "--peaks", wf.counts.peaks, *_verbose(wf), "-p", str(s.threads)]
            if wf.counts.barcodes:
                argv += ["--barcodes", wf.counts.barcodes]
            stages.append(Stage(phase, argv + flags, store["counts"]))
        elif phase == "qc":
            tsv = str(out / "02_qc.tsv")
            argv = [tool, "-i", store["qc"], "-f", s.input, "-p", wf.counts.peaks, "--table", tsv,
                    "-n", str(s.threads), *_verbose(wf)]
            if wf.qc.tss_gtf:
                argv += ["-t", wf.qc.tss_gtf]
            else:  # --min-tsse needs --tss
                if "--min-tsse" in flags:
                    i = flags.index("--min-tsse")
                    flags = flags[:i] + flags[i + 2:]
            stages.append(Stage(phase, argv + flags, store["qc"], copy_from=store["counts"], extra_outputs=[tsv]))
        elif phase == "features":
            argv = [tool, "-i", store["features"], *common]
            stages.append(Stage(phase, argv + flags, store["features"], copy_from=store["qc"]))
        elif phase == "doublets":
            argv = [tool, "-i", store["features"], "-o", store["doublets"], *common]
            stem = store["doublets"].removesuffix(".zarr")
            stages.append(Stage(phase, argv + flags, store["doublets"],
                                extra_outputs=[stem + ".doublets.zarr", stem + ".doublet_scores.tsv",
                                               stem + ".doublet_hist.tsv"]))
        elif phase == "graph":
            argv = [tool, "-i", store["graph"], "--use-rep", "X_spectral", *common]
            stages.append(Stage(phase, argv + flags, store["graph"], copy_from=store["doublets"]))
        elif phase == "cluster":
            argv = [tool, "-i", store["cluster"], *common]
            stages.append(Stage(phase, argv + flags, store["cluster"], copy_from=store["graph"]))
    return stages


PROFILE = Profile(
    name="atac", label="Single-cell ATAC", summary="Chromatin accessibility of a single-cell ATAC-seq sample.",
    input_label="fragments.tsv.gz (bgzip + tabix, with .tbi)", input_suffixes=(".tsv.gz", ".bed.gz", ".fragments.tsv.gz"),
    phases=PHASES, phase_models=PHASE_MODELS, deps=DEPS, tools=TOOLS, stores=STORES, takes_seed=TAKES_SEED,
    optional=("doublets",), build=build, build_explore=build_explore, build_qc_view=None,
    titles={"counts": "Counts", "qc": "QC", "features": "Features", "doublets": "Doublets", "graph": "Graph",
            "umap": "UMAP", "cluster": "Cluster"},
    blurbs={"counts": "Peak-by-cell counts of the fragments file over the peaks given. Run it first.",
            "qc": "Per-cell gates on fragments and TSS enrichment. Nothing is removed here: cells failing a gate are flagged.",
            "features": "Spectral embedding of the peaks of the cells that pass QC. The scree shows the eigenvalue of each component.",
            "doublets": "Optional. Scrublet-style doublet detection; removes the flagged cells.",
            "graph": "Nearest-neighbour graph on the spectral components.",
            "umap": "2-D layout for display only.", "cluster": "Leiden clustering."},
    views=frozenset({("qc", "metrics"), ("doublets", "scores"), ("doublets", "hist"), ("umap", "embedding")}))
register(PROFILE, AtacWorkflow)
