"""Turn a ``Workflow`` into the CLI commands that reproduce it.

One ``Stage`` per active phase with a CLI tool. ``cellNeighbors`` and ``cellCluster`` write into
the store they read, so those stages copy the previous store first (``copy_from``): every phase
keeps its own store, which is what a later cache keys on.

Only flags whose value differs from the schema default are emitted, plus the run-wide seed and
threads. A parameter marked ``pending`` in the schema (the CLI lacks it) raises
``PendingFlagError`` when it is set. Diagnostic sweeps (``build_explore``) run on a copy and never
touch the stores of the analysis.
"""
from __future__ import annotations

import os
import re
import shlex
from dataclasses import dataclass, field
from pathlib import Path

from cellTools.workflow.schema import PHASES, ClusterExplore, Contrast, field_meta
from cellTools.workflow.state import Workflow

TOOLS = {"qc": "cellQC-rna", "features": "cellRNA", "doublets": "cellDoublet-rna",
         "graph": "cellNeighbors", "cluster": "cellCluster", "markers": "cellMarkers"}
TAKES_SEED = {"cellRNA", "cellDoublet-rna", "cellCluster", "cellMarkers"}
STORES = {"qc": "01_qc.zarr", "features": "02_features.zarr", "doublets": "03_doublets.zarr",
          "graph": "04_graph.zarr", "umap": "04_umap.zarr", "cluster": "05_cluster.zarr",
          "markers": "06_markers.tsv"}
# The layout is computed by this module (umap-learn, or the umapx binary), run as a Python process; "python3" is swapped
# for the running interpreter by the backend.
UMAP_MODULE = ["python3", "-m", "cellTools.ui.umap"]


class PendingFlagError(ValueError):
    """A set parameter maps to a CLI flag that does not exist yet."""


@dataclass
class Stage:
    phase: str
    argv: list[str]
    output: str
    copy_from: str | None = None
    extra_outputs: list[str] = field(default_factory=list)

    def shell(self) -> str:
        cmd = shlex.join(self.argv)
        if self.copy_from:
            # replace the stage's own store: cp -r onto an existing directory would nest the copy in it
            out = shlex.quote(self.output)
            return f"rm -rf {out} && cp -r {shlex.quote(self.copy_from)} {out} && {cmd}"
        return cmd


def _escape(label: str) -> str:
    """A label or column name as ``--contrast`` takes it: ``,`` ``:`` ``\\`` ``@`` and ``=`` are backslash-escaped."""
    return re.sub(r"([\\,:@=])", r"\\\1", label)


def _contrast_arg(c: Contrast) -> str:
    b = "rest" if c.b == "rest" else ",".join(_escape(x) for x in c.b)
    arg = f"{','.join(_escape(x) for x in c.a)}:{b}"
    if c.within is not None:
        arg += f"@{_escape(c.within.column)}={','.join(_escape(x) for x in c.within.ids)}"
    return arg


def _flags(wf: Workflow, phase: str) -> list[str]:
    out: list[str] = []
    for model_cls, name, value in wf.tool_fields(phase):
        meta = field_meta(model_cls, name)
        if not meta.get("always") and value == meta.get("cli_default", model_cls.model_fields[name].default):
            continue
        if meta.get("pending"):
            raise PendingFlagError(
                f"{model_cls.__name__.lower()}.{name} ({meta.get('flag')}) is not implemented in the CLI yet")
        flag = meta["flag"]
        if flag is None:
            continue
        if isinstance(value, list):  # one flag per item: --contrast
            out += [x for item in value for x in (flag, _contrast_arg(item))]
        elif isinstance(value, bool):
            if meta.get("onoff"):  # a switch that defaults on: --only-pos false
                out += [flag, "true" if value else "false"]
            elif value:
                out.append(flag)
        elif value is not None:
            out += [flag, os.path.abspath(str(value)) if meta.get("file") else str(value)]
    return out


def _paths(wf: Workflow) -> dict[str, str]:
    """Store path per phase; a skipped doublets phase passes the features store on."""
    out = Path(wf.settings.outdir)
    paths = {p: str(out / name) for p, name in STORES.items()}
    if not wf.doublets.enabled:
        paths["doublets"] = paths["features"]
    return paths


def _umap_stage(wf: Workflow, store: dict[str, str]) -> Stage:
    """The umap module on a copy of the graph store (display only: the cluster stage does not read it)."""
    s = wf.settings
    argv = [*UMAP_MODULE, store["umap"], "-p", str(s.threads), "--seed", str(s.seed)]
    if wf.features.use_pcs is not None:  # a number, or auto-*: the umap CLI reads the count cellRNA stored
        argv += ["--n-pcs", str(wf.features.use_pcs)]
    argv += _flags(wf, "umap")
    return Stage("umap", argv, store["umap"], copy_from=store["graph"])


def _verbose(wf: Workflow) -> list[str]:
    """The stderr verbosity flag of the Rust tools for ``settings.verbosity``: none, ``-v`` or ``-vv``."""
    return {"low": [], "medium": ["-v"], "high": ["-vv"]}[wf.settings.verbosity]


def build(wf: Workflow, phases: tuple[str, ...] = PHASES) -> list[Stage]:
    """The stages for ``phases`` (default all active ones with a CLI tool), in order."""
    s = wf.settings
    if not s.input or not s.outdir:
        raise ValueError("settings.input and settings.outdir must be set")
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
# umap-learn. The layout depends on the input and the seed only, so editing a gate never invalidates it.
QC_VIEW_QC, QC_VIEW_TABLE, QC_VIEW_STORE, QC_VIEW_PCS = "qc_all.zarr", "qc_all.tsv", "qc_view.zarr", 30


def build_qc_view(wf: Workflow) -> list[Stage]:
    """Three stages under ``<outdir>/explore/``: cellQC-rna with all gates off, cellRNA, umap-learn."""
    s = wf.settings
    if not s.input or not s.outdir:
        raise ValueError("settings.input and settings.outdir must be set")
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
        Stage("umap", [*UMAP_MODULE, view, "-p", threads, "--seed", seed], view),
    ]


def script(wf: Workflow) -> str:
    """A shell script with the commands, for the export button and for colleagues."""
    lines = ["#!/usr/bin/env bash", "set -euo pipefail", f"mkdir -p {shlex.quote(wf.settings.outdir)}"]
    lines += [st.shell() for st in build(wf)]
    return "\n".join(lines) + "\n"
