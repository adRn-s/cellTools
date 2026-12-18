"""Turn a ``Workflow`` into the CLI commands that reproduce it.

One ``Stage`` per active phase with a CLI tool; the modality profile (``wf.profile``) decides which.
``cellNeighbors`` and ``cellCluster`` write into the store they read, so those stages copy the previous store first (``copy_from``): every phase
keeps its own store, which is what a later cache keys on.

Only flags whose value differs from the schema default are emitted, plus the run-wide seed and
threads. A parameter marked ``pending`` in the schema (the CLI lacks it) raises
``PendingFlagError`` when it is set. Diagnostic sweeps (``build_explore``) run on a copy and never
touch the stores of the analysis.
"""
from __future__ import annotations

import os
import shlex
import sys
from dataclasses import dataclass, field
from pathlib import Path

from cellTools.workflow.schema import field_meta
from cellTools.workflow.state import Workflow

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
    pre: list[list[str]] = field(default_factory=list)  # commands run first: mkdir, a file the tool reads

    def shell(self, python: str = "python3") -> str:
        """One shell line. ``python`` replaces the leading ``python3`` of a Python step (shell syntax, not quoted)."""
        def join(argv: list[str]) -> str:
            if argv and argv[0] == "python3":
                return " ".join([python, *(shlex.quote(a) for a in argv[1:])])
            return shlex.join(argv)

        cmd = join(self.argv)
        parts = [join(p) for p in self.pre]
        if self.copy_from:
            # replace the stage's own store: cp -r onto an existing directory would nest the copy in it
            out = shlex.quote(self.output)
            parts.append(f"rm -rf {out} && cp -r {shlex.quote(self.copy_from)} {out}")
        parts.append(cmd)
        return " && ".join(parts)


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
            out += [x for item in value for x in (flag, item.cli())]
        elif isinstance(value, bool):
            if meta.get("onoff"):  # a switch that defaults on: --only-pos false
                out += [flag, "true" if value else "false"]
            elif value:
                out.append(flag)

        elif value is not None:
            out += [flag, os.path.abspath(str(value)) if meta.get("file") else str(value)]
    return out


def _paths(wf: Workflow) -> dict[str, str]:
    """Store path per phase; a skipped optional phase passes the store it reads on."""
    out = Path(wf.settings.outdir)
    paths = {p: str(out / name) for p, name in wf.profile.stores.items()}
    for p in wf.profile.optional:
        if not wf.active(p):
            paths[p] = paths[wf.profile.deps[p][0]]
    return paths


def _verbose(wf: Workflow) -> list[str]:
    """The stderr verbosity flag of the Rust tools for ``settings.verbosity``: none, ``-v`` or ``-vv``."""
    return {"low": [], "medium": ["-v"], "high": ["-vv"]}[wf.settings.verbosity]


def build(wf: Workflow, phases: tuple[str, ...] | None = None) -> list[Stage]:
    """The stages for ``phases`` (default all active ones with a CLI tool), in order."""
    s = wf.settings
    if not s.input or not s.outdir:
        raise ValueError("settings.input and settings.outdir must be set")
    return wf.profile.build(wf, phases or wf.profile.phases)


def build_explore(wf: Workflow, phase: str) -> Stage:
    """A diagnostic sweep for ``phase`` (only ``cluster``): runs on a copy of the graph store."""
    return wf.profile.build_explore(wf, phase)


def build_qc_view(wf: Workflow) -> list[Stage]:
    """The stages of the QC screen's all-cells view; modalities without one raise ``ValueError``."""
    if wf.profile.build_qc_view is None:
        raise ValueError(f"the {wf.modality} workflow has no all-cells QC view")
    if not wf.settings.input or not wf.settings.outdir:
        raise ValueError("settings.input and settings.outdir must be set")
    return wf.profile.build_qc_view(wf)


# Picks the Python that runs the script's Python steps. First one that imports cellTools wins: $CELLTOOLS_PYTHON, then the
# active pixi env, the active venv (uv run sets VIRTUAL_ENV), the interpreter of the app that exported the script, the
# active conda env, the system python3. ``{exporter}`` is filled in at export time.
_PYTHON_PICK = """\
cands=("${{CELLTOOLS_PYTHON:-}}")
if [ -n "${{PIXI_ENVIRONMENT_NAME:-}}" ]; then cands+=("${{CONDA_PREFIX:+$CONDA_PREFIX/bin/python}}"); fi
cands+=("${{VIRTUAL_ENV:+$VIRTUAL_ENV/bin/python}}" {exporter} "${{CONDA_PREFIX:+$CONDA_PREFIX/bin/python}}" python3)
PY=
for c in "${{cands[@]}}"; do
  if [ -n "$c" ] && "$c" -c 'import cellTools' 2>/dev/null; then PY=$c; break; fi
done
[ -n "$PY" ] || {{ echo "no python with cellTools found; set CELLTOOLS_PYTHON" >&2; exit 1; }}"""


def script(wf: Workflow) -> str:
    """A shell script with the commands, for the export button and for colleagues."""
    stages = build(wf)
    lines = ["#!/usr/bin/env bash", "set -euo pipefail"]
    lines.append(_PYTHON_PICK.format(exporter=shlex.quote(sys.executable)))
    lines.append(f"mkdir -p {shlex.quote(wf.settings.outdir)}")
    lines += [st.shell('"$PY"') for st in stages]
    return "\n".join(lines) + "\n"
