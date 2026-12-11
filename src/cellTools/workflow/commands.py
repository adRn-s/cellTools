"""Turn a ``Workflow`` into the CLI commands that reproduce it.

One ``Stage`` per phase. The Rust tools ``cellNeighbors`` and ``cellCluster`` write into the
store they read, so those stages copy the previous store first (``copy_from``): every phase
keeps its own store, which is what a later cache keys on.

Only flags whose value differs from the schema default are emitted, plus the run-wide seed and
threads. A flag marked ``pending`` in the schema (the CLI lacks it) raises ``PendingFlagError``
when it is set.
"""
from __future__ import annotations

import shlex
from dataclasses import dataclass, field
from pathlib import Path

from cellTools.workflow.schema import PHASE_MODELS, PHASES, field_meta
from cellTools.workflow.state import Workflow

# phase -> (executable, tools that take --seed / -p)
TOOLS = {"qc": "cellQC-rna", "features": "cellRNA", "graph": "cellNeighbors", "cluster": "cellCluster"}
TAKES_SEED = {"cellRNA", "cellCluster"}
STORES = {"qc": "01_qc.zarr", "features": "02_features.zarr", "graph": "03_graph.zarr",
          "cluster": "04_cluster.zarr"}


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
        return f"cp -r {shlex.quote(self.copy_from)} {shlex.quote(self.output)} && {cmd}" if self.copy_from else cmd


def _flags(wf: Workflow, phase: str) -> list[str]:
    model_cls, model = PHASE_MODELS[phase], getattr(wf, phase)
    out: list[str] = []
    for name, info in model_cls.model_fields.items():
        value = getattr(model, name)
        if value == info.default:
            continue
        meta = field_meta(model_cls, name)
        if meta.get("pending"):
            raise PendingFlagError(f"{phase}.{name} ({meta.get('flag')}) is not implemented in the CLI yet")
        flag = meta["flag"]
        if isinstance(value, bool):
            if value:
                out.append(flag)
        elif value is not None:
            out += [flag, str(value)]
    return out


def build(wf: Workflow, phases: tuple[str, ...] = PHASES) -> list[Stage]:
    """The stages for ``phases`` (default all with a CLI tool), in order."""
    s = wf.settings
    if not s.input or not s.outdir:
        raise ValueError("settings.input and settings.outdir must be set")
    out = Path(s.outdir)
    store = {p: str(out / name) for p, name in STORES.items()}
    stages: list[Stage] = []
    for phase in phases:
        tool = TOOLS.get(phase)
        if tool is None:
            continue  # umap: no CLI command yet
        extra = ["-p", str(s.threads)]
        if tool in TAKES_SEED:
            extra += ["--seed", str(s.seed)]
        flags = _flags(wf, phase)
        if phase == "qc":
            argv = [tool, "-i", s.input, "-o", store["qc"], "--table", str(out / "01_qc.tsv")]
            stages.append(Stage(phase, argv + flags, store["qc"], extra_outputs=[str(out / "01_qc.tsv")]))
        elif phase == "features":
            argv = [tool, "-i", store["qc"], "-o", store["features"], *extra]
            stages.append(Stage(phase, argv + flags, store["features"]))
        elif phase == "graph":
            argv = [tool, "-i", store["graph"], *extra]
            stages.append(Stage(phase, argv + flags, store["graph"], copy_from=store["features"]))
        elif phase == "cluster":
            argv = [tool, "-i", store["cluster"], *extra]
            stages.append(Stage(phase, argv + flags, store["cluster"], copy_from=store["graph"]))
    return stages


def script(wf: Workflow) -> str:
    """A shell script with the commands, for the export button and for colleagues."""
    lines = ["#!/usr/bin/env bash", "set -euo pipefail", f"mkdir -p {shlex.quote(wf.settings.outdir)}"]
    lines += [st.shell() for st in build(wf)]
    return "\n".join(lines) + "\n"
