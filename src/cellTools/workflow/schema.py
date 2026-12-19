"""Parameter schema shared by every modality: field metadata, run-wide settings, graph, umap and cluster.

The parameter models of a modality's own phases are in ``cellTools.workflow.modalities.<modality>``.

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

import os
from typing import Any, Literal, Union

from pydantic import BaseModel, ConfigDict, Field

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
        "umapx", "--engine", "Implementation that computes the layout. umapx (Rust, needs the umapx binary "
        "next to the other cellTools binaries) lays out the graph of the graph phase: it does no neighbour "
        "search, ignores 'precomputed knn' (always on) and has no start-up cost. umap-learn starts a new "
        "process on every Run, not only the first (about 10 s of imports plus numba compilation before each fit).")
    n_neighbors: int = P(15, "--n-neighbors", "Neighbours used by UMAP's own graph.")
    min_dist: float = P(0.5, "--min-dist", "Minimum distance between points in the layout; lower = "
                        "tighter clumps.")
    spread: float = P(1.0, "--spread", "Effective scale of embedded points.")
    metric: str = P("euclidean", "--metric", "Distance metric in PCA space.")
    precomputed_knn: bool = P(False, "--precomputed-knn", "Feed umap-learn the graph of the graph phase instead of "
                              "its own neighbour search. Saves about 15 s on the first fit of a Run; the layout "
                              "differs no more than a change of seed does (docs/benchmarks/umap_precomputed_knn.md). "
                              "Needs graph n_neighbors >= n_neighbors - 1 and the euclidean metric.", advanced=True)


class Cluster(_Model):
    """Leiden clustering (``cellCluster``)."""

    resolution: float | Auto = P(
        1.0, "--resolution", "Leiden resolution: higher = more, smaller clusters.",
        recommend={"rule": "auto: finest resolution whose seeded runs agree (mean pairwise ARI >= 0.9)",
                   "status": "diagnostic", "doc": "docs/benchmarks/cluster_resolution_auto.md"})
    restarts: int = P(10, "--restarts", "Seeded Leiden runs; the highest-modularity one is kept.")
    min_cluster_size: int = P(10, "--min-cluster-size", "Clusters smaller than this are merged (0 = off).")
    unweighted: bool = P(False, "--unweighted", "Ignore edge weights (Seurat-like).")
    quality: Literal["modularity", "cpm"] = P("modularity", "--quality", "Leiden quality function.",
                                              advanced=True)


class Settings(_Model):
    """Run-wide settings. ``threads`` and ``verbosity`` are machine-specific and not saved to the shared file."""

    input: str = P("", None, "10x filtered_feature_bc_matrix.h5 of the sample.")
    input_sha256: str = P("", None, "Fingerprint (sha256) of the input file's contents, taken once so a "
                          "colleague can check they start from the same data. Empty = not taken.")
    input_bytes: int = P(0, None, "Size of the input file when the fingerprint was taken.")
    outdir: str = P("", None, "Directory for the stage outputs (one Zarr store per phase).")
    seed: int = P(0, "--seed", "Random seed for PCA, HVG, doublet simulation and Leiden. Setting it to 'random' "
                  "draws one; the integer drawn is what the workflow stores.")
    threads: int = P(16, "-p", "Threads for each tool.")
    verbosity: Literal["low", "medium", "high"] = P(
        "medium", None, "How much the tools write to the run log. low: only what a tool always prints; "
        "medium (-v): checkpoints such as counts kept and removed, thresholds and stage times; "
        "high (-vv): all progress details. It changes the log only, never a result.")


def _sweep_seeds_default() -> int:
    """cellCluster's CELLTOOLS_SEED_SWEEPS when set (the same default as --sweep-seeds), else 5."""
    raw = os.environ.get("CELLTOOLS_SEED_SWEEPS", "")
    if not raw:
        return 5
    try:
        return int(raw)
    except ValueError:
        raise ValueError(f"CELLTOOLS_SEED_SWEEPS must be an integer (got {raw!r})") from None


class ClusterExplore(_Model):
    """Diagnostic resolution sweep (``cellCluster --mode sweep``): never changes the analysis."""

    resolution_min: float = P(0.2, "--resolution-min", "Lowest resolution of the sweep.")
    resolution_max: float = P(2.0, "--resolution-max", "Highest resolution of the sweep.")
    resolution_step: float = P(0.2, "--resolution-step", "Step of the sweep.")
    seeds: int = P(
        _sweep_seeds_default(), "--sweep-seeds",
        "Seeded Leiden runs per resolution. With 2 or more, the sweep also reports how much the runs "
        "agree (pairwise ARI, 1 = identical clusters) and the spread of the cluster count. It costs this "
        "many times the time of a single run per resolution (1 = one run, no stability). The stability "
        "is a reproducibility diagnostic, not a recommendation of a resolution: see "
        "docs/benchmarks/cluster_resolution_auto.md.")


class Explore(_Model):
    cluster: ClusterExplore = Field(default_factory=ClusterExplore)


def field_meta(model: type[BaseModel], name: str) -> dict:
    """The ``json_schema_extra`` metadata of one field."""
    return dict(model.model_fields[name].json_schema_extra or {})
