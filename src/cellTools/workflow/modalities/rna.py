"""The RNA modality: parameter models, phases, stores and the command builder of the RNA workflow.

Phases run in order ``qc`` -> ``features`` -> ``doublets`` (optional) -> ``graph`` -> ``umap`` / ``cluster`` ->
``markers``. Everything the other modalities share (``P``, ``Graph``, ``Umap``, ``Cluster``, ``Settings``) is in
``cellTools.workflow.schema``; the field metadata is described there.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Annotated, Any, Literal, Union

from pydantic import BeforeValidator, Field, model_validator

from cellTools.workflow import commands
from cellTools.workflow.commands import Stage, _flags, _paths, _verbose
from cellTools.workflow.profile import Profile, register
from cellTools.workflow.schema import (
    Auto,
    Cluster,
    ClusterExplore,
    Graph,
    Num,
    NumOrAuto,
    P,
    Umap,
    _Model,
    field_meta,
)
from cellTools.workflow.state import Workflow


class QC(_Model):
    """Per-cell gates. Nothing is removed here: cells failing a gate get ``pass_qc`` = false."""

    mt_prefix: str = P("MT-", "--mt-prefix",
                       "Prefix of mitochondrial genes, case-sensitive: MT- (human), mt- (mouse). "
                       "A wrong prefix gives 0% mito for every cell.")
    min_genes: NumOrAuto = P(
        200, "--min-genes", "Keep cells with at least this many detected genes. Low values are "
        "empty droplets or dying cells.",
        recommend={"rule": "auto: MAD lower bound (3 x 1.4826 x MAD) on log1p n_genes",
                   "status": "opt-in", "apply": "auto", "doc": "README cellQC-rna"})
    max_pct_mt: Num = P(
        20, "--max-pct-mt", "Keep cells with less than this % mitochondrial counts. High values "
        "mean broken membranes. Nuclei have almost none, so a mito gate does little there.",
        recommend={"rule": "numeric only: no data-derived rule (pct_mt is near zero in nuclei)",
                   "status": "none", "doc": "README cellQC-rna"})
    max_genes: NumOrAuto | None = P(
        None, "--max-genes", "Keep cells with at most this many genes (upper outliers are often "
        "doublets).",
        recommend={"rule": "auto: MAD upper bound on log1p n_genes", "status": "unvalidated"})
    min_counts: NumOrAuto | None = P(
        None, "--min-counts", "Keep cells with at least this many UMIs.",
        recommend={"rule": "auto: MAD lower bound on log1p counts", "status": "unvalidated"})
    max_counts: NumOrAuto | None = P(
        None, "--max-counts", "Keep cells with at most this many UMIs.",
        recommend={"rule": "auto: MAD upper bound on log1p counts", "status": "unvalidated"})
    min_complexity: Num | None = P(
        None, "--min-complexity", "Keep cells with log10(genes)/log10(UMIs) at least this. "
        "Low complexity = few genes carry most reads.")
    min_pct_mt: Num | None = P(
        None, "--min-pct-mt", "Keep cells with at least this % mito; rarely "
        "needed.")


class Features(_Model):
    """Gene filter, normalisation, highly variable genes and PCA (``cellRNA``)."""

    min_cells: int = P(3, "--min-cells", "Drop genes detected in fewer cells than this.")
    target_sum: float = P(10000, "--target-sum", "Library size to normalise each cell to before log1p.")
    n_hvg: int = P(
        2000, "--n-hvg", "Number of highly variable genes used for PCA. Results vary by dataset and "
        "runtime grows steeply with it.",
        recommend={"rule": "none: no defensible data-derived rule was found", "status": "none",
                   "doc": "docs/benchmarks/scrna_pcs_hvg_auto.md"})
    hvg_preset: Literal["seurat_v3", "seurat", "cell_ranger", "pearson_residuals"] | None = P(
        None, "--hvg-preset", "Bundle HVG method and parameters of another framework.")
    pca_input: Literal["scaled_log1p", "pearson_residuals"] = P(
        "scaled_log1p", "--pca-input", "PCA on scaled log-normalised HVGs, or on analytic Pearson "
        "residuals (closest to SCTransform in this toolbox).")
    n_pcs: int = P(50, "--n-pcs", "Principal components to compute.")
    scale_max: float = P(10, "--scale-max", "Clip scaled values at this value.")
    select_pcs: Literal["none", "elbow", "asymptote", "jackstraw", "both"] = P(
        "asymptote", "--select-pcs", "Compute a suggested number of PCs and store it (also feeds "
        "the scree plot). Needed for use_pcs = auto-*. It only suggests: the embedding and the "
        "default use_pcs are unchanged.", cli_default="none",
        recommend={"rule": "asymptote: first PC within 0.1 of the scree plateau (11-20 of 50 on "
                           "3 sets)", "status": "studio-default", "apply": "asymptote",
                   "doc": "docs/benchmarks/scrna_pcs_hvg_auto.md"})
    use_pcs: int | Literal["auto-asymptote", "auto-elbow", "auto-jackstraw"] | None = P(
        None, "--n-dims", "How many of the computed PCs the graph uses (None = all). Chosen on the "
        "scree of this phase; auto-* take the count stored by select_pcs.",
        tool_phase="graph",
        recommend={"rule": "auto-asymptote", "status": "opt-in", "apply": "auto-asymptote",
                   "doc": "docs/benchmarks/scrna_pcs_hvg_auto.md"})
    # advanced
    hvg_method: Literal["loess_variance", "binned_dispersion", "pearson_residuals"] | None = P(
        None, "--hvg-method", "HVG algorithm (overrides the preset's).", advanced=True)
    hvg_span: float = P(0.3, "--hvg-span", "loess_variance: span of the variance trend.", advanced=True)
    pca_theta: float = P(100, "--pca-theta", "pca_input = pearson_residuals: negative-binomial theta.",
                         advanced=True)
    jackstraw_replicates: int = P(100, "--jackstraw-replicates", "JackStraw permutation replicates.",
                                  advanced=True)
    jackstraw_prop: float = P(0.05, "--jackstraw-prop", "JackStraw: fraction of HVGs permuted per "
                              "replicate.", advanced=True)
    jackstraw_alpha: float = P(0.05, "--jackstraw-alpha", "JackStraw: per-PC significance cut-off.",
                               advanced=True)


class Doublets(_Model):
    """Scrublet-style doublet removal (``cellDoublet-rna``). Optional; removes cells."""

    enabled: bool = P(False, None, "Run doublet detection and drop the flagged cells before the graph.")
    expected_doublet_rate: float = P(0.06, "--expected-doublet-rate",
                                     "Expected fraction of doublets (10x: about 0.8% per 1000 cells loaded).")
    threshold: str = P(
        "auto", "--threshold", "auto, valley, expected, estimate, or a score between 0 and 1. With no "
        "valley, auto flags the top expected_doublet_rate fraction (stderr says so).",
        recommend={"rule": "auto: valley between the two score modes, else the expected-rate cut",
                   "status": "default", "doc": "docs/doublet_tools.md"})
    sim_ratio: NumOrAuto = P("auto", "--sim-ratio", "Simulated doublets per observed cell.",
                             recommend={"rule": "auto: split-half reliability 0.95, clamped to 1-4",
                                        "status": "default", "doc": "docs/benchmarks/doublet_auto_params.md"})
    n_neighbors: int | Auto = P(
        "auto", "--n-neighbors", "Neighbours in the doublet score's kNN.",
        recommend={"rule": "auto: grid around 0.5 sqrt(n), chosen by leave-one-out log-loss",
                   "status": "default", "doc": "docs/benchmarks/doublet_auto_params.md"})
    n_pcs: str = P(
        "auto-ensemble", "--n-pcs", "PCs of the doublet kNN space: a number, auto-ensemble, "
        "auto-asymptote, auto-elbow or auto-jackstraw.",
        recommend={"rule": "auto-ensemble: asymptote choice scored again at 2x and 4x",
                   "status": "default", "doc": "docs/benchmarks/doublet_auto_params.md"})




def _label(v: Any) -> Any:
    """Group labels are strings; an integer is its decimal text (``0`` -> ``"0"``)."""
    if isinstance(v, int) and not isinstance(v, bool):
        return str(v)
    return v


Label = Annotated[str, BeforeValidator(_label)]


class Within(_Model):
    """Restrict a contrast to the cells whose ``column`` value is in ``ids`` (``within``)."""

    column: str = Field(min_length=1, description="Cluster column of the store, or a metadata column.")
    ids: list[Label] = Field(min_length=1, description="Kept values of the column (non-empty, no repeats).")

    @model_validator(mode="after")
    def _ids(self) -> Within:
        if len(set(self.ids)) != len(self.ids):
            raise ValueError("an id is listed twice in within")
        return self


def _escape(label: str) -> str:
    """A label or column name as ``--contrast`` takes it: ``,`` ``:`` ``\\`` ``@`` and ``=`` are backslash-escaped."""
    return re.sub(r"([\\,:@=])", r"\\\1", label)


class Contrast(_Model):
    """One contrast: the groups of side ``a`` against side ``b`` (groups, or ``rest``: every other cell)."""

    a: list[Label] = Field(description="Groups of side A (non-empty).")
    b: Union[list[Label], Literal["rest"]] = Field(description="Groups of side B (non-empty), or 'rest'.")
    within: Within | None = Field(
        default=None, description="Keep only the cells whose column is in ids, on both sides of the contrast.")

    @model_validator(mode="after")
    def _sides(self) -> Contrast:
        if not self.a:
            raise ValueError("side a is empty")
        if isinstance(self.b, list) and not self.b:
            raise ValueError("side b is empty")
        if len(set(self.a)) != len(self.a):
            raise ValueError("a group is listed twice in side a")
        if isinstance(self.b, list):
            if len(set(self.b)) != len(self.b):
                raise ValueError("a group is listed twice in side b")
            both = sorted(set(self.a) & set(self.b))
            if both:
                raise ValueError(f"group {both[0]!r} is on both sides")
        return self

    def cli(self) -> str:
        """The ``--contrast`` argument: ``a1,a2:b1,b2`` or ``a:rest``, plus ``@column=id,id`` for ``within``."""
        b = "rest" if self.b == "rest" else ",".join(_escape(x) for x in self.b)
        arg = f"{','.join(_escape(x) for x in self.a)}:{b}"
        if self.within is not None:
            arg += f"@{_escape(self.within.column)}={','.join(_escape(x) for x in self.within.ids)}"
        return arg


class Markers(_Model):
    """Marker genes per group (``cellMarkers``): a rank-sum test per gene and contrast. Leaf phase:
    ``umap`` is display only and is not an input."""

    groupby: str = P("leiden", "--groupby",
                     "Cluster column of the cluster store or a metadata column: the groups of every contrast.",
                     always=True, recommend={"rule": "the cluster ids", "status": "default",
                                             "doc": "docs/cellstudio/markers_contract.md"})
    metadata: str | None = P(
        None, "--metadata",
        "TSV of cell metadata: barcode in the first column, one column per grouping. Read when the run "
        "starts; its content is part of the run hash. Empty: none.",
        file=True, recommend={"rule": "none: group by the cluster store", "status": "none",
                              "doc": "docs/cellstudio/markers_contract.md"})
    contrasts: list[Contrast] = P(
        [], "--contrast",
        "Each contrast compares a set of clusters with another set or with all other cells. Empty: every "
        "cluster against the rest.",
        recommend={"rule": "[] = every cluster against the rest", "status": "none",
                   "doc": "docs/cellstudio/markers_contract.md"})
    test: Literal["wilcoxon", "mast", "pseudobulk"] = P(
        "wilcoxon", "--test",
        "Rank-sum test (wilcoxon, default). mast: MAST hurdle model; pseudobulk: edgeR on per-sample sums. "
        "mast and pseudobulk run in R and need R with MAST or edgeR.",
        recommend={"rule": "rank-sum, tie-corrected", "status": "default",
                   "doc": "docs/cellstudio/markers_contract.md"})
    sample: str | None = P(
        None, "--sample",
        "pseudobulk only, required: the column (cluster store or metadata) that gives the sample of each cell, "
        "at most 100 values. Each (sample, side) pair is one replicate.",
        when=("test", "pseudobulk"),
        recommend={"rule": "none: required for pseudobulk", "status": "none",
                   "doc": "docs/cellstudio/markers_contract.md"})
    min_cells: int = P(
        10, "--min-cells",
        "pseudobulk only: a (sample, side) profile with fewer cells is dropped. Fewer than 3 kept samples on "
        "a side refuses the run.", ge=1, when=("test", "pseudobulk"),
        recommend={"rule": "10 cells per profile", "status": "default",
                   "doc": "docs/cellstudio/markers_contract.md"})
    design: Literal["auto", "group", "sample+group"] = P(
        "auto", "--design",
        "pseudobulk only: auto is sample+group when every kept sample has cells on both sides, else group. "
        "group: one group term. sample+group: a sample term is added.",
        when=("test", "pseudobulk"),
        recommend={"rule": "sample+group when every sample has both sides", "status": "default",
                   "doc": "docs/cellstudio/markers_contract.md"})
    tie_correct: bool = P(
        True, "--tie-correct",
        "On: tie-corrected variance with continuity correction, as R. Off: scanpy's default.",
        onoff=True, recommend={"rule": "R wilcox.test behaviour; false = scanpy default",
                               "status": "studio-default", "doc": "docs/cellstudio/markers_contract.md"})
    logfc_method: Literal["seurat", "scanpy"] = P(
        "seurat", "--logfc-method",
        "seurat: log2 of mean expression in the original scale plus 1, difference of the two sides. "
        "scanpy: log2 ratio of the exponentiated means.",
        recommend={"rule": "Seurat avg_log2FC", "status": "default",
                   "doc": "docs/cellstudio/markers_contract.md"})
    min_logfc: float = P(
        0.25, "--min-logfc",
        "A gene is tested only if its log2 fold change is at least this large (with only_pos, only in the "
        "positive direction).", ge=0,
        recommend={"rule": "Seurat logfc.threshold", "status": "default",
                   "doc": "docs/cellstudio/markers_contract.md"})
    min_pct: float = P(
        0.08, "--min-pct",
        "A gene is tested only if detected in at least this fraction of the cells of one side.", ge=0, le=1,
        recommend={"rule": "between Seurat 0.1 and the original analysis 0.05", "status": "studio-default",
                   "doc": "docs/cellstudio/markers_contract.md"})
    only_pos: bool = P(
        True, "--only-pos",
        "On: only genes higher in side a are tested and listed, so 'a vs b' shows markers of a. Off: genes "
        "higher in b are listed too (negative log2fc).",
        onoff=True, recommend={"rule": "positive markers only; Seurat only.pos is false",
                               "status": "studio-default", "doc": "docs/cellstudio/markers_contract.md"})
    max_cells_per_group: int | None = P(
        None, "--max-cells-per-group",
        "Each side of a contrast is downsampled to at most this many cells (seeded).", ge=1,
        recommend={"rule": "no downsampling", "status": "none", "doc": "docs/cellstudio/markers_contract.md"})
    p_adjust: Literal["bh", "holm"] = P(
        "bh", "--p-adjust",
        "BH controls the false discovery rate and assumes independence or positive dependence between genes. "
        "Holm controls the family-wise error rate under any dependence and is never less powerful than "
        "Bonferroni. Either way the correction runs over all genes of the store, and cells are not independent "
        "samples and the clusters were defined from the same data, so these p-values are inflated: use them to "
        "rank genes.",
        recommend={"rule": "Benjamini-Hochberg", "status": "studio-default",
                   "doc": "docs/cellstudio/markers_contract.md"})
    write_all: bool = P(
        False, "--write-all",
        "Also write the genes that were not tested, for the volcano. The file grows to clusters x genes rows.")

    @model_validator(mode="after")
    def _pseudobulk(self) -> Markers:
        if self.test == "pseudobulk" and not self.sample:
            raise ValueError("pseudobulk needs sample: the column that names the sample of each cell")
        return self




PHASES = ("qc", "features", "doublets", "graph", "umap", "cluster", "markers")
PHASE_MODELS = {"qc": QC, "features": Features, "doublets": Doublets, "graph": Graph, "umap": Umap,
                "cluster": Cluster, "markers": Markers}
# What each phase reads. ``umap`` is display only: nothing depends on it, so it never blocks ``cluster``.
DEPS = {"qc": (), "features": ("qc",), "doublets": ("features",), "graph": ("doublets",), "umap": ("graph",),
        "cluster": ("graph",), "markers": ("cluster",)}
TOOLS = {"qc": "cellQC-rna", "features": "cellRNA", "doublets": "cellDoublet-rna",
         "graph": "cellNeighbors", "cluster": "cellCluster", "markers": "cellMarkers"}
TAKES_SEED = frozenset({"cellRNA", "cellDoublet-rna", "cellCluster", "cellMarkers"})
STORES = {"qc": "01_qc.zarr", "features": "02_features.zarr", "doublets": "03_doublets.zarr",
          "graph": "04_graph.zarr", "umap": "04_umap.zarr", "cluster": "05_cluster.zarr",
          "markers": "06_markers.tsv"}


class RnaWorkflow(Workflow):
    modality: Literal["rna"] = "rna"
    qc: QC = Field(default_factory=QC)
    features: Features = Field(default_factory=Features)
    doublets: Doublets = Field(default_factory=Doublets)
    graph: Graph = Field(default_factory=Graph)
    umap: Umap = Field(default_factory=Umap)
    cluster: Cluster = Field(default_factory=Cluster)
    markers: Markers = Field(default_factory=Markers)


def _umap_stage(wf: Workflow, store: dict[str, str]) -> Stage:
    """The umap module on a copy of the graph store (display only: the cluster stage does not read it)."""
    s = wf.settings
    argv = [*commands.UMAP_MODULE, store["umap"], "-p", str(s.threads), "--seed", str(s.seed)]
    if wf.features.use_pcs is not None:  # a number, or auto-*: the umap CLI reads the count cellRNA stored
        argv += ["--n-pcs", str(wf.features.use_pcs)]
    argv += _flags(wf, "umap")
    return Stage("umap", argv, store["umap"], copy_from=store["graph"])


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
        if phase == "qc":
            tsv = str(out / "01_qc.tsv")
            argv = [tool, "-i", s.input, "-o", store["qc"], "--table", tsv, *_verbose(wf)]
            stages.append(Stage(phase, argv + flags, store["qc"], extra_outputs=[tsv]))
        elif phase == "features":
            argv = [tool, "-i", store["qc"], "-o", store["features"], *common]
            stages.append(Stage(phase, argv + flags, store["features"]))
        elif phase == "doublets":
            argv = [tool, "-i", store["features"], "-o", store["doublets"], *common]
            stem = store["doublets"].removesuffix(".zarr")
            stages.append(Stage(phase, argv + flags, store["doublets"],
                                extra_outputs=[stem + ".doublets.zarr", stem + ".doublet_scores.tsv",
                                               stem + ".doublet_hist.tsv"]))
        elif phase == "graph":
            argv = [tool, "-i", store["graph"], *common]
            stages.append(Stage(phase, argv + flags, store["graph"], copy_from=store["doublets"]))
        elif phase == "cluster":
            argv = [tool, "-i", store["cluster"], *common]
            stages.append(Stage(phase, argv + flags, store["cluster"], copy_from=store["graph"]))
        elif phase == "markers":
            # reads the cluster store and writes a file beside it: no copy, no store to replace
            csv = store["markers"].removesuffix(".tsv") + ".csv"
            argv = [tool, "-i", store["cluster"], "-o", store["markers"], *flags,
                    "--seed", str(s.seed), "-p", str(s.threads), *_verbose(wf)]
            stages.append(Stage(phase, argv, store["markers"], extra_outputs=[csv]))
    return stages


def build_explore(wf: Workflow, phase: str) -> Stage:
    """A diagnostic sweep for ``phase`` (only ``cluster``): runs on a copy of the graph store."""
    if phase != "cluster":
        raise ValueError(f"no exploration is defined for phase {phase!r}")
    store, out = _paths(wf), Path(wf.settings.outdir)
    target = str(out / "explore" / "cluster_sweep.zarr")
    argv = ["cellCluster", "-i", target, "--mode", "sweep", "-p", str(wf.settings.threads),
            "--seed", str(wf.settings.seed), *_verbose(wf)]
    ex = wf.explore.cluster
    for name in ClusterExplore.model_fields:
        argv += [field_meta(ClusterExplore, name)["flag"], str(getattr(ex, name))]
    return Stage("cluster", argv, target, copy_from=store["graph"])


# The QC screen's "all cells on a UMAP" (never part of the analysis): QC with every gate off, a fixed PCA,
# umap-learn (umapx needs the cellNeighbors graph, which this view does not compute). The layout depends on
# the input and the seed only, so editing a gate never invalidates it.
QC_VIEW_QC, QC_VIEW_TABLE, QC_VIEW_STORE, QC_VIEW_PCS = "qc_all.zarr", "qc_all.tsv", "qc_view.zarr", 30


def build_qc_view(wf: Workflow) -> list[Stage]:
    """Three stages under ``<outdir>/explore/``: cellQC-rna with all gates off, cellRNA, umap-learn."""
    s = wf.settings
    d = Path(s.outdir) / "explore"
    qc, tsv, view = str(d / QC_VIEW_QC), str(d / QC_VIEW_TABLE), str(d / QC_VIEW_STORE)
    threads, seed = str(s.threads), str(s.seed)
    # the defaults min_genes=200 and max_pct_mt=20 are on; 0 and 101 cannot remove a cell
    off = ["--min-genes", "0", "--max-pct-mt", "101"]
    return [
        Stage("qc", ["cellQC-rna", "-i", s.input, "-o", qc, "--table", tsv, "--mt-prefix", wf.qc.mt_prefix, *off,
                     *_verbose(wf)], qc, extra_outputs=[tsv]),
        Stage("features", ["cellRNA", "-i", qc, "-o", view, "-p", threads, "--seed", seed,
                           "--n-pcs", str(QC_VIEW_PCS), *_verbose(wf)], view),
        Stage("umap", [*commands.UMAP_MODULE, view, "-p", threads, "--seed", seed, "--engine", "umap-learn"], view),
    ]



PROFILE = Profile(
    name="rna", label="Single-cell RNA", summary="Gene expression counts of a single-cell RNA-seq sample.",
    input_label="10x filtered_feature_bc_matrix.h5", input_suffixes=(".h5",),
    phases=PHASES, phase_models=PHASE_MODELS, deps=DEPS, tools=TOOLS, stores=STORES, takes_seed=TAKES_SEED,
    optional=("doublets",), build=build, build_explore=build_explore, build_qc_view=build_qc_view,
    titles={"qc": "QC", "features": "Features", "doublets": "Doublets", "graph": "Graph", "umap": "UMAP",
            "cluster": "Cluster", "markers": "Markers"},
    blurbs={"qc": "Per-cell gates. Nothing is removed here: cells failing a gate are flagged.",
            "features": "Gene filter, normalisation, highly variable genes and PCA.",
            "doublets": "Optional. Scrublet-style doublet detection; removes the flagged cells.",
            "graph": "Nearest-neighbour graph on the PCs chosen in features.",
            "umap": "2-D layout for display only.", "cluster": "Leiden clustering.",
            "markers": "Differential expression per cluster: markers of each group against the rest or against another group."},
    views=frozenset({("qc", "cells"), ("qc", "umap"), ("features", "scree"), ("doublets", "scores"),
                     ("doublets", "hist"), ("cluster", "sweep"), ("umap", "embedding"),
                     *(("markers", v) for v in ("groups", "table", "volcano", "dotplot", "engines"))}))
register(PROFILE, RnaWorkflow)
