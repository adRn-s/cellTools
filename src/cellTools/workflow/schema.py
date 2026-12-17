"""Parameter schema of the RNA workflow: one pydantic model per phase.

This is the single source of truth for the web UI form, the CLI command builder, the saved
YAML/JSON file and (later) the MCP tool definitions. Every field carries its metadata in
``json_schema_extra`` (see ``P``):

- ``flag``: the CLI flag it maps to (``None`` for a value the builder places itself)
- ``tool_phase``: the phase whose tool receives the flag, when it is not the field's own
  (``features.use_pcs`` is chosen on the scree but is a ``cellNeighbors`` flag)
- ``guide``: one or two sentences for the "?" help icon
- ``recommend``: how a recommended value is obtained and how well that is backed
  (``rule``, ``status`` from ``STATUS_LABELS``, ``doc``)
- ``pending``: the CLI flag does not exist yet; the builder refuses to emit it
- ``advanced``: shown behind an "Advanced" toggle in the UI

Defaults mirror the CLI defaults; ``tests/test_workflow.py`` checks them against each tool's
``--help``, so the file cannot drift silently. ``Explore`` models hold the settings of the
diagnostic sweeps, apart from the parameters that define the analysis.
"""
from __future__ import annotations

from typing import Annotated, Any, Literal, Union

from pydantic import BaseModel, BeforeValidator, ConfigDict, Field, model_validator

Auto = Literal["auto"]
Num = Union[float, int]
NumOrAuto = Union[float, int, Auto]

# Internal status -> what the UI says.
STATUS_LABELS = {
    "default": "tool default",
    "studio-default": "default in cellStudio, off in the tool",
    "opt-in": "available, not the default",
    "diagnostic": "shows stability only, not a recommendation",
    "none": "no data-derived rule",
    "unvalidated": "suggested by a rule that is not validated",
}


def P(default: Any, flag: str | None, guide: str, *, recommend: dict | None = None,
      pending: bool = False, advanced: bool = False, tool_phase: str | None = None, when: tuple[str, str] | None = None,
      cli_default: Any = None, onoff: bool = False, file: bool = False, always: bool = False,
      **kw: Any) -> Any:
    """A schema field with its UI/CLI metadata. ``cli_default``: the tool's own default, when the
    schema default differs (the builder then always passes the flag). ``file``: the value is a path
    whose content the run hash fingerprints (sha256 and size) and the command makes absolute.
    ``always``: the flag is passed even at its default (the contract names it on every run)."""
    extra: dict[str, Any] = {"flag": flag, "guide": guide, "pending": pending, "advanced": advanced}
    if cli_default is not None:
        extra["cli_default"] = cli_default
    if always:
        extra["always"] = True
    if onoff:
        extra["onoff"] = True
    if file:
        extra["file"] = True
    if tool_phase:
        extra["tool_phase"] = tool_phase
    if when:
        extra["when"] = when
    if recommend:
        assert recommend["status"] in STATUS_LABELS, recommend
        extra["recommend"] = {**recommend, "label": STATUS_LABELS[recommend["status"]]}
    return Field(default=default, description=guide, json_schema_extra=extra, **kw)


class _Model(BaseModel):
    model_config = ConfigDict(extra="forbid", validate_assignment=True, validate_default=True)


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
        None, "--max-counts", "Keep cells with at most this many UMIs (martzloff: 50000).",
        recommend={"rule": "auto: MAD upper bound on log1p counts", "status": "unvalidated"})
    min_complexity: Num | None = P(
        None, "--min-complexity", "Keep cells with log10(genes)/log10(UMIs) at least this "
        "(martzloff: 0.8). Low complexity = few genes carry most reads.")
    min_pct_mt: Num | None = P(
        None, "--min-pct-mt", "Keep cells with at least this % mito (martzloff: 0.07); rarely "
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
        "scree of this phase; auto-* take the count stored by select_pcs (martzloff: 18).",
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


class Graph(_Model):
    """Nearest-neighbour graph (``cellNeighbors``) on the PCs chosen in the features phase."""

    n_neighbors: int | Auto = P(
        15, "-k", "Non-self neighbours per cell. Larger = smoother graph and fewer clusters.",
        recommend={"rule": "auto: round(0.5 sqrt(n_cells)), at least 5", "status": "opt-in",
                   "apply": "auto", "doc": "docs/benchmarks/neighbors_k_auto.md"})
    method: Literal["exact", "hnsw"] = P("exact", "--method", "Exact or approximate (HNSW) kNN search.")
    weights: Literal["umap", "binary"] = P("umap", "--weights", "Edge weights of the graph.")


class Umap(_Model):
    """2-D layout for display (``python -m cellTools.ui.umap``). Display only:
    nothing downstream depends on it."""

    engine: Literal["umap-learn", "umapx"] = P(
        "umap-learn", "--engine", "Implementation that computes the layout. umapx (Rust, needs the umapx binary "
        "next to the other cellTools binaries) lays out the graph of the graph phase: it does no neighbour "
        "search, ignores 'precomputed knn' (always on) and has no start-up cost. umap-learn starts a new "
        "process on every Run, not only the first (about 10 s of imports plus numba compilation before each fit).")
    n_neighbors: int = P(15, "--n-neighbors", "Neighbours used by UMAP's own graph (martzloff: 12).")
    min_dist: float = P(0.5, "--min-dist", "Minimum distance between points in the layout; lower = "
                        "tighter clumps (martzloff: 0.4).")
    spread: float = P(1.0, "--spread", "Effective scale of embedded points.")
    metric: str = P("euclidean", "--metric", "Distance metric in PCA space.")
    precomputed_knn: bool = P(False, "--precomputed-knn", "Feed umap-learn the graph of the graph phase instead of "
                              "its own neighbour search. Saves about 15 s on the first fit of a Run; the layout "
                              "differs no more than a change of seed does (docs/benchmarks/umap_precomputed_knn.md). "
                              "Needs graph n_neighbors >= n_neighbors - 1 and the euclidean metric.", advanced=True)


class Cluster(_Model):
    """Leiden clustering (``cellCluster``)."""

    resolution: float | Auto = P(
        1.0, "--resolution", "Leiden resolution: higher = more, smaller clusters (martzloff: 0.15).",
        recommend={"rule": "auto: finest resolution whose seeded runs agree (mean pairwise ARI >= 0.9)",
                   "status": "diagnostic", "doc": "docs/benchmarks/cluster_resolution_auto.md"})
    restarts: int = P(10, "--restarts", "Seeded Leiden runs; the highest-modularity one is kept.")
    min_cluster_size: int = P(10, "--min-cluster-size", "Clusters smaller than this are merged (0 = off).")
    unweighted: bool = P(False, "--unweighted", "Ignore edge weights (Seurat-like).")
    quality: Literal["modularity", "cpm"] = P("modularity", "--quality", "Leiden quality function.",
                                              advanced=True)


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


class Settings(_Model):
    """Run-wide settings. ``threads`` and ``verbosity`` are machine-specific and not saved to the shared file."""

    input: str = P("", None, "10x filtered_feature_bc_matrix.h5 of the sample.")
    input_sha256: str = P("", None, "Fingerprint (sha256) of the input file's contents, taken once so a "
                          "colleague can check they start from the same data. Empty = not taken.")
    input_bytes: int = P(0, None, "Size of the input file when the fingerprint was taken.")
    outdir: str = P("", None, "Directory for the stage outputs (one Zarr store per phase).")
    seed: int = P(0, "--seed", "Random seed for PCA, HVG, doublet simulation and Leiden.")
    threads: int = P(4, "-p", "Threads for each tool.")
    verbosity: Literal["low", "medium", "high"] = P(
        "medium", None, "How much the tools write to the run log. low: only what a tool always prints; "
        "medium (-v): checkpoints such as counts kept and removed, thresholds and stage times; "
        "high (-vv): all progress details. It changes the log only, never a result.")


class ClusterExplore(_Model):
    """Diagnostic resolution sweep (``cellCluster --mode sweep``): never changes the analysis."""

    resolution_min: float = P(0.2, "--resolution-min", "Lowest resolution of the sweep.")
    resolution_max: float = P(2.0, "--resolution-max", "Highest resolution of the sweep.")
    resolution_step: float = P(0.2, "--resolution-step", "Step of the sweep.")
    seeds: int = P(
        5, "--sweep-seeds",
        "Seeded Leiden runs per resolution. With 2 or more, the sweep also reports how much the runs "
        "agree (pairwise ARI, 1 = identical clusters) and the spread of the cluster count. It costs this "
        "many times the time of a single run per resolution (1 = one run, no stability). The stability "
        "is a reproducibility diagnostic, not a recommendation of a resolution: see "
        "docs/benchmarks/cluster_resolution_auto.md.")


class Explore(_Model):
    cluster: ClusterExplore = Field(default_factory=ClusterExplore)


# Phases in run order. ``doublets`` can be switched off (enabled = False) and is then skipped.
PHASES = ("qc", "features", "doublets", "graph", "umap", "cluster", "markers")
PHASE_MODELS: dict[str, type[_Model]] = {
    "qc": QC, "features": Features, "doublets": Doublets, "graph": Graph, "umap": Umap,
    "cluster": Cluster, "markers": Markers}


def field_meta(model: type[BaseModel], name: str) -> dict:
    """The ``json_schema_extra`` metadata of one field."""
    return dict(model.model_fields[name].json_schema_extra or {})
