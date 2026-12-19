"""The multiome modality: the RNA and ATAC branches of one 10x multiome sample, joined by a weighted nearest-neighbour
graph (WNN).

Each branch is an ordinary RNA or ATAC workflow rooted in its own subdirectory (``rna/``, ``atac/``): its stages and
stores come from that modality's ``build``. The join reads the cells each branch keeps. Phases run in this order:
``rna_*``, ``atac_*``, ``doublets`` (optional joint doublet call), ``wnn``, then the display ``umap`` and the
``cluster`` of the WNN graph.
"""
from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Literal

from pydantic import Field

from cellTools.workflow.commands import Stage, _flags, _paths, _verbose
from cellTools.workflow.modalities import atac, rna
from cellTools.workflow.profile import Profile, register
from cellTools.workflow.schema import P, _Model
from cellTools.workflow.state import Workflow

RNA_PHASES = ("qc", "features", "doublets", "graph", "umap", "cluster")
ATAC_PHASES = ("counts", "qc", "features", "doublets", "graph", "umap", "cluster")
JOIN_PHASES = ("doublets", "wnn", "umap", "cluster")
PHASES = tuple(f"rna_{p}" for p in RNA_PHASES) + tuple(f"atac_{p}" for p in ATAC_PHASES) + JOIN_PHASES

# The ATAC cell whitelist: the barcodes the RNA input and the ATAC counts share. Written by cellTools.pairing before the
# counts stage runs, and the overlap between the two modalities is checked there.
GEX_BARCODES = "atac/00_gex_barcodes.txt"
PAIRING = ["python3", "-m", "cellTools.pairing"]
PREP = "prep"  # an .h5mu input is split into prep/rna.h5ad and prep/atac.zarr


class Counts(_Model):
    """Peak-by-cell counts of the ATAC branch. By default ``cellCountMatrix-atac`` counts the fragments over the
    peaks for the cells of the RNA input. With an ATAC store, that store is used instead (its cells restricted to those
    of the RNA input). An .h5mu input brings both modalities and needs neither. The fragments are always needed:
    ATAC QC reads them."""

    fragments: str = P("", None, "Fragments file of the ATAC data (bgzip + tabix). Required.", file=True)
    peaks: str = P("", None, "Peak BED of the ATAC features (BED3+, 0-based half-open). Required.", file=True)
    chrom_sizes: str = P("", None, "Chromosome sizes, name<TAB>length. Required.", file=True)
    store: str = P("", None, "ATAC count matrix of an earlier run (Zarr store). Empty = count the fragments over the "
                   "peaks. Not used with an .h5mu input.", file=True)
    min_overlap: float = P(0.5, None, "Fail the counts phase when fewer than this share of the RNA barcodes is in "
                           "the ATAC data. Used with an ATAC store or an .h5mu input.", ge=0, le=1)


class Doublets(_Model):
    """Joint doublet call (``cellDoublet-multiome``) over the RNA and ATAC doublet scores. Optional: it needs the
    RNA and the ATAC doublet phases switched on. Its kept cells feed the WNN."""

    enabled: bool = P(False, None, "Run the joint call and join the RNA and ATAC on its kept cells.")
    mode: Literal["any", "both", "rank"] = P(
        "any", "--mode", "any: a cell is removed when either modality flags it; both: when both do; "
        "rank: the top expected rate by mean within-modality rank.", always=True)
    expected_doublet_rate: float = P(0.06, "--expected-doublet-rate", "Expected doublet fraction (rank mode).")


class Wnn(_Model):
    """Weighted nearest neighbours of the RNA PCs and the ATAC spectral components (``cellWNN``)."""

    n_dims1: int = P(30, "--n-dims1", "RNA principal components of the RNA neighbour graph.", always=True)
    n_neighbors: int = P(15, "-k", "Neighbours per cell in each modality.")


PHASE_MODELS = {f"rna_{p}": rna.PHASE_MODELS[p] for p in RNA_PHASES}
PHASE_MODELS |= {f"atac_{p}": Counts if p == "counts" else atac.PHASE_MODELS[p] for p in ATAC_PHASES}
PHASE_MODELS |= {"doublets": Doublets, "wnn": Wnn, "umap": rna.PHASE_MODELS["umap"],
                 "cluster": rna.PHASE_MODELS["cluster"]}

DEPS = {
    "rna_qc": (), "rna_features": ("rna_qc",), "rna_doublets": ("rna_features",), "rna_graph": ("rna_doublets",),
    "rna_umap": ("rna_graph",), "rna_cluster": ("rna_graph",),
    "atac_counts": (), "atac_qc": ("atac_counts",), "atac_features": ("atac_qc",),
    "atac_doublets": ("atac_features",), "atac_graph": ("atac_doublets",), "atac_umap": ("atac_graph",),
    "atac_cluster": ("atac_graph",),
    "doublets": ("rna_doublets", "atac_doublets"),
    "wnn": ("rna_graph", "atac_graph", "doublets"),
    "umap": ("wnn",), "cluster": ("wnn",),
}

STORES = {f"rna_{p}": f"rna/{rna.STORES[p]}" for p in RNA_PHASES}
STORES |= {f"atac_{p}": f"atac/{atac.STORES[p]}" for p in ATAC_PHASES}
STORES |= {"doublets": "doublets", "wnn": "wnn/01_wnn.zarr", "umap": "wnn/02_umap.zarr",
           "cluster": "wnn/03_cluster.zarr"}

TOOLS = {f"rna_{p}": rna.TOOLS[p] for p in RNA_PHASES if p in rna.TOOLS}
TOOLS |= {f"atac_{p}": atac.TOOLS[p] for p in ATAC_PHASES if p in atac.TOOLS}
TOOLS |= {"doublets": "cellDoublet-multiome", "wnn": "cellWNN", "cluster": "cellCluster"}
TAKES_SEED = rna.TAKES_SEED | atac.TAKES_SEED | {"cellWNN"}


class MultiomeWorkflow(Workflow):
    modality: Literal["multiome"] = "multiome"
    rna_qc: rna.QC = Field(default_factory=rna.QC)
    rna_features: rna.Features = Field(default_factory=rna.Features)
    rna_doublets: rna.Doublets = Field(default_factory=rna.Doublets)
    rna_graph: rna.Graph = Field(default_factory=rna.Graph)
    rna_umap: rna.Umap = Field(default_factory=rna.Umap)
    rna_cluster: rna.Cluster = Field(default_factory=rna.Cluster)
    atac_counts: Counts = Field(default_factory=Counts)
    atac_qc: atac.QC = Field(default_factory=atac.QC)
    atac_features: atac.Features = Field(default_factory=atac.Features)
    atac_doublets: atac.Doublets = Field(default_factory=atac.Doublets)
    atac_graph: atac.AtacGraph = Field(default_factory=atac.AtacGraph)
    atac_umap: atac.Umap = Field(default_factory=atac.Umap)
    atac_cluster: atac.Cluster = Field(default_factory=atac.Cluster)
    doublets: Doublets = Field(default_factory=Doublets)
    wnn: Wnn = Field(default_factory=Wnn)
    umap: rna.Umap = Field(default_factory=rna.Umap)
    cluster: rna.Cluster = Field(default_factory=rna.Cluster)


def _h5mu(wf: Workflow) -> bool:
    return wf.settings.input.endswith(".h5mu")


def _prep(wf: Workflow, name: str) -> str:
    return str(Path(wf.settings.outdir) / PREP / name)


def _rna_input(wf: Workflow) -> str:
    return _prep(wf, "rna.h5ad") if _h5mu(wf) else wf.settings.input


def _atac_store(wf: Workflow) -> str:
    return _prep(wf, "atac.zarr") if _h5mu(wf) else wf.atac_counts.store


def _branch(wf: Workflow, branch: str) -> Workflow:
    """The single-modality workflow of one branch, rooted in its own subdirectory of the outdir. Its stages and
    stores are the branch's, so the branch builds with the modality's own code."""
    s = wf.settings
    out = str(Path(s.outdir) / branch)
    if branch == "rna":
        return rna.RnaWorkflow(settings=s.model_copy(update={"outdir": out, "input": _rna_input(wf)}), qc=wf.rna_qc,
                               features=wf.rna_features, doublets=wf.rna_doublets, graph=wf.rna_graph,
                               umap=wf.rna_umap, cluster=wf.rna_cluster)
    counts = atac.Counts(peaks=wf.atac_counts.peaks, chrom_sizes=wf.atac_counts.chrom_sizes,
                         barcodes=str(Path(s.outdir) / GEX_BARCODES))
    return atac.AtacWorkflow(settings=s.model_copy(update={"outdir": out, "input": wf.atac_counts.fragments}),
                             counts=counts, qc=wf.atac_qc, features=wf.atac_features, doublets=wf.atac_doublets,
                             graph=wf.atac_graph, umap=wf.atac_umap, cluster=wf.atac_cluster)


def _split_h5mu(wf: Workflow) -> list[str]:
    return [*PAIRING, "split-h5mu", "--input", wf.settings.input, "--outdir", str(Path(wf.settings.outdir) / PREP)]


def _counts_stage(wf: Workflow, counts: Stage) -> None:
    """The counts stage gets the cell whitelist (RNA barcodes, or those shared with the ATAC store) and, with an ATAC
    store, imports that store instead of counting the fragments."""
    barcodes = str(Path(wf.settings.outdir) / GEX_BARCODES)
    store = _atac_store(wf)
    if _h5mu(wf) and wf.atac_counts.store:
        raise ValueError("an .h5mu input holds the ATAC counts: clear the ATAC store of the counts phase")
    if _h5mu(wf):
        counts.pre.append(_split_h5mu(wf))
    whitelist = [*PAIRING, "whitelist", "--rna", _rna_input(wf), "-o", barcodes]
    if store:
        whitelist += ["--atac-store", store, "--min-overlap", str(wf.atac_counts.min_overlap)]
    counts.pre.append(whitelist)
    if store:
        counts.argv = [*PAIRING, "import-store", "--store", store, "--barcodes", barcodes, "-o", counts.output]


def _branch_stages(wf: Workflow, branch: str, phases: tuple[str, ...]) -> list[Stage]:
    base = tuple(p[len(branch) + 1:] for p in phases if p.startswith(branch + "_"))
    if not base:
        return []
    branch_wf = _branch(wf, branch)
    stages = branch_wf.profile.build(branch_wf, base)
    for st in stages:
        if branch == "atac" and st.phase == "counts":
            _counts_stage(wf, st)
        elif branch == "rna" and st.phase == "qc" and _h5mu(wf):
            st.pre.append(_split_h5mu(wf))
    return [dataclasses.replace(st, phase=f"{branch}_{st.phase}") for st in stages]


def _join_stages(wf: Workflow, phases: tuple[str, ...]) -> list[Stage]:
    s = wf.settings
    out = Path(s.outdir)
    rna_wf, atac_wf = _branch(wf, "rna"), _branch(wf, "atac")
    rna_store, atac_store = _paths(rna_wf), _paths(atac_wf)
    merge = wf.active("doublets")
    if merge and not (rna_wf.active("doublets") and atac_wf.active("doublets")):
        raise ValueError("the joint doublet call needs both the RNA and the ATAC doublet phases switched on")
    d = out / STORES["doublets"]
    wnn, umap, cluster = out / STORES["wnn"], out / STORES["umap"], out / STORES["cluster"]
    stages: list[Stage] = []
    if "doublets" in phases and merge:
        scores = [rna_store["doublets"], atac_store["doublets"]]
        argv = ["cellDoublet-multiome", "--rna-scores", scores[0].removesuffix(".zarr") + ".doublet_scores.tsv",
                "--atac-scores", scores[1].removesuffix(".zarr") + ".doublet_scores.tsv",
                "-o", str(d / "multiome.tsv"),
                "--rna-store", rna_store["features"], "--rna-output", str(d / "rna.zarr"),
                "--atac-store", atac_store["features"], "--atac-output", str(d / "atac.zarr"),
                *_verbose(wf), *_flags(wf, "doublets")]
        stages.append(Stage("doublets", argv, str(d), pre=[["mkdir", "-p", str(d)]]))
    if "wnn" in phases:
        # the WNN reads the cells each branch keeps; the joint call, when on, decides the kept cells
        rna_in = str(d / "rna.zarr") if merge else rna_store["doublets"]
        atac_in = str(d / "atac.zarr") if merge else atac_store["doublets"]
        argv = ["cellWNN", "--input1", rna_in, "--input2", atac_in, "-o", str(wnn),
                "-p", str(s.threads), "--seed", str(s.seed), *_verbose(wf), *_flags(wf, "wnn")]
        stages.append(Stage("wnn", argv, str(wnn)))
    if "umap" in phases:
        stages.append(atac._umap_stage(wf, {"umap": str(umap), "graph": str(wnn), "knn_key": "wnn"}))
    if "cluster" in phases:
        argv = ["cellCluster", "-i", str(cluster), "--graph", "wnn_connectivities", "--key-added", "wnn_leiden",
                "-p", str(s.threads), "--seed", str(s.seed), *_verbose(wf), *_flags(wf, "cluster")]
        stages.append(Stage("cluster", argv, str(cluster), copy_from=str(wnn)))
    return stages


def build(wf: Workflow, phases: tuple[str, ...]) -> list[Stage]:
    """The stages for ``phases`` (the active ones with a CLI tool), in profile order. Every stage first makes the
    directory of its output."""
    stages: list[Stage] = []
    for branch in ("rna", "atac"):
        stages += _branch_stages(wf, branch, phases)
    stages += _join_stages(wf, phases)
    out = Path(wf.settings.outdir)
    for st in stages:
        parent = Path(st.output).parent
        if parent != out:
            st.pre.insert(0, ["mkdir", "-p", str(parent)])
    order = {p: i for i, p in enumerate(PHASES)}
    return sorted(stages, key=lambda st: order[st.phase])


def build_explore(wf: Workflow, phase: str) -> Stage:
    raise ValueError(f"no exploration is defined for phase {phase!r} of the multiome workflow")


TITLES = {"rna_qc": "RNA QC", "rna_features": "RNA Features", "rna_doublets": "RNA Doublets",
          "rna_graph": "RNA Graph", "rna_umap": "RNA UMAP", "rna_cluster": "RNA Cluster",
          "atac_counts": "ATAC Counts", "atac_qc": "ATAC QC", "atac_features": "ATAC Features",
          "atac_doublets": "ATAC Doublets", "atac_graph": "ATAC Graph", "atac_umap": "ATAC UMAP",
          "atac_cluster": "ATAC Cluster", "doublets": "Joint doublets", "wnn": "WNN graph",
          "umap": "WNN UMAP", "cluster": "WNN cluster"}
BLURBS = {f"rna_{p}": rna.PROFILE.blurbs[p] for p in RNA_PHASES}
BLURBS |= {f"atac_{p}": atac.PROFILE.blurbs[p] for p in ATAC_PHASES}
BLURBS |= {"doublets": "Optional. Joint call over the RNA and ATAC doublet scores; removes the flagged cells from "
                       "both modalities before the WNN.",
           "wnn": "Weighted nearest neighbours of the RNA and ATAC branches, on the cells each branch keeps.",
           "umap": "2-D layout of the WNN graph for display only.",
           "cluster": "Leiden clustering of the WNN graph."}
VIEWS = frozenset({(f"rna_{p}", n) for p, n in rna.PROFILE.views} | {(f"atac_{p}", n) for p, n in atac.PROFILE.views}
                  | {("umap", "embedding")})

PROFILE = Profile(
    name="multiome", label="Multiome (RNA + ATAC)",
    summary="One 10x multiome sample: the RNA branch and the ATAC branch, joined by WNN.",
    input_label="10x multiome filtered_feature_bc_matrix.h5, an RNA .h5ad (ATAC counts in the counts phase), or a "
                "cellMuData .h5mu (RNA + ATAC)", input_suffixes=(".h5", ".h5ad", ".h5mu"),
    phases=PHASES, phase_models=PHASE_MODELS, deps=DEPS, tools=TOOLS, stores=STORES, takes_seed=TAKES_SEED,
    optional=("rna_doublets", "atac_doublets", "doublets"), build=build, build_explore=build_explore,
    build_qc_view=None, titles=TITLES, blurbs=BLURBS, views=VIEWS,
)
register(PROFILE, MultiomeWorkflow)
