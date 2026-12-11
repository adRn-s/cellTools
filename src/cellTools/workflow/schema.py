"""Parameter schema of the RNA workflow: one pydantic model per phase.

This is the single source of truth for the web UI form, the CLI command builder,
the saved YAML/JSON file and (later) the MCP tool definitions. Every field carries
its metadata in ``json_schema_extra`` (see ``P``):

- ``flag``: the CLI flag it maps to (``None`` for a value the builder places itself)
- ``guide``: one or two sentences for the "?" help icon
- ``recommend``: how a recommended value is obtained and how well that is backed
  (``rule``, ``status`` in ``default|opt-in|diagnostic|none|unvalidated``, ``doc``)
- ``pending``: the CLI flag does not exist yet; the builder refuses to emit it

Defaults mirror the CLI defaults; ``tests/test_workflow.py`` checks them against
each tool's ``--help``, so the file cannot drift silently.
"""
from __future__ import annotations

from typing import Any, Literal, Union

from pydantic import BaseModel, ConfigDict, Field

Auto = Literal["auto"]
Num = Union[float, int]
NumOrAuto = Union[float, int, Auto]


def P(default: Any, flag: str | None, guide: str, *, recommend: dict | None = None,
      pending: bool = False, ui: str | None = None, **kw: Any) -> Any:
    """A schema field with its UI/CLI metadata."""
    extra = {"flag": flag, "guide": guide, "pending": pending}
    if recommend:
        extra["recommend"] = recommend
    if ui:
        extra["ui"] = ui
    return Field(default=default, description=guide, json_schema_extra=extra, **kw)


class _Phase(BaseModel):
    model_config = ConfigDict(extra="forbid", validate_assignment=True)


class QC(_Phase):
    """Per-cell gates. Nothing is removed here: cells failing a gate get ``pass_qc`` = false."""

    mt_prefix: str = P("MT-", "--mt-prefix",
                       "Prefix of mitochondrial genes, case-sensitive: MT- (human), mt- (mouse). "
                       "A wrong prefix gives 0% mito for every cell.")
    min_genes: NumOrAuto = P(
        200, "--min-genes", "Keep cells with at least this many detected genes. Low values are empty "
        "droplets or dying cells.",
        recommend={"rule": "auto: MAD lower bound (3 x 1.4826 x MAD) on log1p n_genes", "status": "opt-in",
                   "doc": "README cellQC-rna"})
    max_pct_mt: Num = P(
        20, "--max-pct-mt", "Keep cells with less than this % mitochondrial counts. High values mean "
        "broken membranes. Nuclei have almost none, so a mito gate does little there.",
        recommend={"rule": "numeric only: no data-derived rule (pct_mt is near zero in nuclei)",
                   "status": "none", "doc": "README cellQC-rna"})
    # Gates martzloff used that the CLI does not have yet (phase 2 of the plan).
    max_genes: NumOrAuto | None = P(None, "--max-genes", "Keep cells with at most this many genes "
                                    "(upper outliers are often doublets).", pending=True,
                                    recommend={"rule": "auto: MAD upper bound on log1p n_genes",
                                               "status": "unvalidated"})
    min_counts: NumOrAuto | None = P(None, "--min-counts", "Keep cells with at least this many UMIs.",
                                     pending=True, recommend={"rule": "auto: MAD lower bound on log1p counts",
                                                              "status": "unvalidated"})
    max_counts: NumOrAuto | None = P(None, "--max-counts", "Keep cells with at most this many UMIs "
                                     "(martzloff: 50000).", pending=True,
                                     recommend={"rule": "auto: MAD upper bound on log1p counts",
                                                "status": "unvalidated"})
    min_complexity: Num | None = P(None, "--min-complexity", "Keep cells with log10(genes)/log10(UMIs) "
                                   "at least this (martzloff: 0.8). Low complexity = few genes carry "
                                   "most reads.", pending=True)
    min_pct_mt: Num | None = P(None, "--min-pct-mt", "Keep cells with at least this % mito (martzloff: "
                               "0.07); rarely needed.", pending=True)


class Features(_Phase):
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
        "none", "--select-pcs", "How to choose how many PCs to use downstream. Computed and stored; "
        "the graph phase reads it with n_dims = auto-*.",
        recommend={"rule": "asymptote: first PC within 0.1 of the scree plateau (11-20 of 50 on 3 sets)",
                   "status": "opt-in", "doc": "docs/benchmarks/scrna_pcs_hvg_auto.md"})


class Graph(_Phase):
    """Nearest-neighbour graph (``cellNeighbors``)."""

    n_dims: int | Literal["auto-asymptote", "auto-elbow", "auto-jackstraw"] | None = P(
        None, "--n-dims", "Use the first N PCs (None = all computed). auto-* take the count chosen in the "
        "features phase (martzloff: 18).",
        recommend={"rule": "auto-asymptote", "status": "opt-in",
                   "doc": "docs/benchmarks/scrna_pcs_hvg_auto.md"})
    n_neighbors: int | Auto = P(
        15, "-k", "Non-self neighbours per cell. Larger = smoother graph and fewer clusters.",
        recommend={"rule": "auto: round(0.5 sqrt(n_cells)), at least 5", "status": "opt-in",
                   "doc": "docs/benchmarks/neighbors_k_auto.md"})
    method: Literal["exact", "hnsw"] = P("exact", "--method", "Exact or approximate (HNSW) kNN search.")
    weights: Literal["umap", "binary"] = P("umap", "--weights", "Edge weights of the graph.")


class Cluster(_Phase):
    """Leiden clustering (``cellCluster``)."""

    resolution: float | Auto = P(
        1.0, "--resolution", "Leiden resolution: higher = more, smaller clusters (martzloff: 0.15).",
        recommend={"rule": "auto: finest resolution whose seeded runs agree (mean pairwise ARI >= 0.9)",
                   "status": "diagnostic", "doc": "docs/benchmarks/cluster_resolution_auto.md"})
    restarts: int = P(10, "--restarts", "Seeded Leiden runs; the highest-modularity one is kept.")
    min_cluster_size: int = P(10, "--min-cluster-size", "Clusters smaller than this are merged (0 = off).")
    unweighted: bool = P(False, "--unweighted", "Ignore edge weights (Seurat-like).")


class Umap(_Phase):
    """2-D layout for display (umap-learn for now; not a CLI command yet)."""

    n_neighbors: int = P(15, None, "Neighbours used by UMAP's own graph (martzloff: 12).", pending=True)
    min_dist: float = P(0.5, None, "Minimum distance between points in the layout; lower = tighter "
                        "clumps (martzloff: 0.4).", pending=True)
    spread: float = P(1.0, None, "Effective scale of embedded points.", pending=True)
    metric: str = P("euclidean", None, "Distance metric in PCA space.", pending=True)


class Settings(_Phase):
    """Run-wide settings."""

    input: str = P("", None, "10x filtered_feature_bc_matrix.h5 of the sample.")
    outdir: str = P("", None, "Directory for the stage outputs (one Zarr store per phase).")
    seed: int = P(0, "--seed", "Random seed for PCA, HVG and Leiden.")
    threads: int = P(4, "-p", "Threads for each tool.")


PHASES = ("qc", "features", "graph", "cluster", "umap")
PHASE_MODELS: dict[str, type[_Phase]] = {
    "qc": QC, "features": Features, "graph": Graph, "cluster": Cluster, "umap": Umap}


def field_meta(model: type[BaseModel], name: str) -> dict:
    """The ``json_schema_extra`` metadata of one field."""
    return dict(model.model_fields[name].json_schema_extra or {})
