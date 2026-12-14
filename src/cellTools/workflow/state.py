"""The workflow document: parameters of every phase, runs, phase status and the decision log.

Phases run in order (``PHASES``). A phase is ``open`` (editable), ``locked`` (read-only; its
output is the input of what follows) or ``stale`` (an earlier phase was reopened, so it was
computed from different input). A phase can only be locked after a run with its current
parameters (``mark_run`` stores a hash of them and of everything upstream). Reopening is allowed
but explicit: later phases become stale and the action goes to the decision log, so a saved file
shows the path taken. ``doublets`` is optional: while ``doublets.enabled`` is false it is skipped
and does not have to be locked.

``auto`` values stay as the user's intent in the parameters; what the tools resolved them to is
kept per run in ``runs[phase].resolved``.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field

from cellTools.workflow.fingerprint import file_fingerprint
from cellTools.workflow.schema import (
    PHASE_MODELS,
    PHASES,
    QC,
    Cluster,
    Doublets,
    Explore,
    Features,
    Graph,
    Settings,
    Umap,
    field_meta,
)

Status = Literal["open", "locked", "stale"]
FORMAT_VERSION = 2
# What each phase reads (doublets is left out of the chain while it is disabled).
DEPS = {"qc": (), "features": ("qc",), "doublets": ("features",), "graph": ("doublets",),
        "umap": ("graph",), "cluster": ("graph",)}


class PhaseLockedError(ValueError):
    """Raised when parameters of a locked phase are edited."""


class InputMismatchError(ValueError):
    """The input file's contents differ from the fingerprint stored in the workflow."""


class Decision(BaseModel):
    time: str
    phase: str
    action: Literal["lock", "reopen", "set", "run", "pin", "fingerprint"]
    detail: dict[str, Any] = Field(default_factory=dict)


class RunRecord(BaseModel):
    """A finished run of one phase: what it ran with and what it produced."""

    params_hash: str
    output: str
    finished: str
    resolved: dict[str, Any] = Field(default_factory=dict)


def _now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


class Workflow(BaseModel):
    model_config = ConfigDict(extra="forbid")

    format: int = FORMAT_VERSION
    settings: Settings = Field(default_factory=Settings)
    qc: QC = Field(default_factory=QC)
    features: Features = Field(default_factory=Features)
    doublets: Doublets = Field(default_factory=Doublets)
    graph: Graph = Field(default_factory=Graph)
    umap: Umap = Field(default_factory=Umap)
    cluster: Cluster = Field(default_factory=Cluster)
    explore: Explore = Field(default_factory=Explore)
    status: dict[str, Status] = Field(default_factory=lambda: {p: "open" for p in PHASES})
    runs: dict[str, RunRecord] = Field(default_factory=dict)
    decisions: list[Decision] = Field(default_factory=list)
    tool_versions: dict[str, str] = Field(default_factory=dict)

    # ---- phases and their parameters ----------------------------------------------------
    def active(self, phase: str) -> bool:
        """False only for ``doublets`` while it is switched off."""
        self._check(phase)
        return phase != "doublets" or self.doublets.enabled

    def upstream(self, phase: str) -> list[str]:
        """Active phases whose output ``phase`` reads, nearest first, through skipped ones."""
        self._check(phase)
        out: list[str] = []
        todo = list(DEPS[phase])
        while todo:
            p = todo.pop(0)
            if self.active(p):
                out.append(p)
            else:
                todo = list(DEPS[p]) + todo
        return out

    def tool_fields(self, phase: str) -> list[tuple[type, str, Any]]:
        """(model class, field name, value) of every parameter the tool of ``phase`` receives."""
        out = []
        for owner, model_cls in PHASE_MODELS.items():
            for name in model_cls.model_fields:
                if (field_meta(model_cls, name).get("tool_phase") or owner) == phase:
                    out.append((model_cls, name, getattr(getattr(self, owner), name)))
        return out

    def params_hash(self, phase: str) -> str:
        """Hash of the phase's parameters, the seed, the input and the hashes upstream of it."""
        self._check(phase)
        st = self.settings
        resolved = self.runs[phase].resolved if phase in self.runs else {}
        # An auto value counts as what it resolved to, so pinning it to that number changes nothing.
        params = {n: (resolved[n] if isinstance(v, str) and v.startswith("auto") and n in resolved else v)
                  for _, n, v in self.tool_fields(phase)}
        payload = {"phase": phase, "input": st.input_sha256 or st.input, "seed": st.seed,
                   "params": params,
                   "upstream": [self.params_hash(p) for p in self.upstream(phase)]}
        return hashlib.sha256(json.dumps(payload, sort_keys=True, default=str).encode()).hexdigest()[:16]

    def is_current(self, phase: str) -> bool:
        """The phase has a run made with its present parameters and upstream."""
        run = self.runs.get(phase)
        return run is not None and run.params_hash == self.params_hash(phase)

    # ---- decisions ----------------------------------------------------------------------
    def _log(self, phase: str, action: str, **detail: Any) -> None:
        self.decisions.append(Decision(time=_now(), phase=phase, action=action, detail=detail))

    def set(self, phase: str, **values: Any) -> None:
        """Change parameters of an open or stale phase; raises ``PhaseLockedError`` if locked."""
        self._check(phase)
        if self.status[phase] == "locked":
            raise PhaseLockedError(f"phase {phase!r} is locked; reopen it first")
        model = getattr(self, phase)
        for k, v in values.items():
            setattr(model, k, v)  # validate_assignment rejects unknown names and bad types
        self._log(phase, "set", **values)

    def mark_run(self, phase: str, output: str, resolved: dict[str, Any] | None = None) -> None:
        """Record a finished run with the current parameters (``resolved``: what ``auto`` became)."""
        self._check(phase)
        if self.status[phase] == "locked":
            raise PhaseLockedError(f"phase {phase!r} is locked; reopen it first")
        self.runs[phase] = RunRecord(params_hash="", output=output, finished=_now(),
                                     resolved=resolved or {})
        self.runs[phase].params_hash = self.params_hash(phase)  # after resolved: see params_hash
        self._log(phase, "run", output=output, resolved=resolved or {})

    def fingerprint_input(self) -> str:
        """Hash the input file's contents (sha256) and keep it; runs then depend on the data, not the path."""
        if not self.settings.input:
            raise ValueError("settings.input is not set")
        self.settings.input_sha256, self.settings.input_bytes = file_fingerprint(self.settings.input)
        self._log("input", "fingerprint", sha256=self.settings.input_sha256, bytes=self.settings.input_bytes)
        return self.settings.input_sha256

    def verify_input(self) -> bool:
        """True if the input file still has the stored fingerprint (also True when none was taken)."""
        if not self.settings.input_sha256:
            return True
        return file_fingerprint(self.settings.input)[0] == self.settings.input_sha256

    def pin(self, phase: str) -> dict[str, Any]:
        """Replace every ``auto`` of a finished run by the number it resolved to; returns what changed.

        The analysis does not change (``params_hash`` counts an auto as its resolved value), so this is
        allowed on a locked phase and keeps runs current.
        """
        self._check(phase)
        if not self.is_current(phase):
            raise ValueError(f"run {phase!r} with its current parameters before pinning it")
        owner = {cls: name for name, cls in PHASE_MODELS.items()}
        changed: dict[str, Any] = {}
        for model_cls, name, value in self.tool_fields(phase):
            resolved = self.runs[phase].resolved
            if isinstance(value, str) and value.startswith("auto") and name in resolved:
                setattr(getattr(self, owner[model_cls]), name, resolved[name])
                changed[f"{owner[model_cls]}.{name}"] = resolved[name]
        self._log(phase, "pin", **changed)
        return changed

    def lock(self, phase: str) -> None:
        """Freeze a phase: needs a run with its current parameters, and earlier phases locked."""
        self._check(phase)
        if not self.active(phase):
            raise ValueError(f"phase {phase!r} is switched off")
        for earlier in PHASES[: PHASES.index(phase)]:
            if self.active(earlier) and self.status[earlier] != "locked":
                raise ValueError(f"lock {earlier!r} before {phase!r}")
        if not self.is_current(phase):
            raise ValueError(f"run {phase!r} with its current parameters before locking it")
        self.status[phase] = "locked"
        self._log(phase, "lock")

    def reopen(self, phase: str) -> list[str]:
        """Unlock a phase; later phases that were locked become stale. Returns those phases."""
        self._check(phase)
        self.status[phase] = "open"
        stale = [p for p in PHASES[PHASES.index(phase) + 1:] if self.status[p] == "locked"]
        for p in stale:
            self.status[p] = "stale"
        self._log(phase, "reopen", made_stale=stale)
        return stale

    def _check(self, phase: str) -> None:
        if phase not in PHASES:
            raise ValueError(f"unknown phase {phase!r}; phases are {', '.join(PHASES)}")

    # ---- files --------------------------------------------------------------------------
    def to_dict(self, shared: bool = False) -> dict:
        """The document as plain data; ``shared`` leaves out machine-specific settings (threads)."""
        data = self.model_dump(mode="json")
        if shared:
            data["settings"].pop("threads", None)
        return data

    def save(self, path: str | Path) -> None:
        """Write the shareable form: JSON (``.json``) or YAML (anything else), without threads."""
        path = Path(path)
        data = self.to_dict(shared=True)
        if path.suffix == ".json":
            path.write_text(json.dumps(data, indent=2) + "\n")
        else:
            path.write_text(yaml.safe_dump(data, sort_keys=False))

    @classmethod
    def load(cls, path: str | Path, *, input: str | None = None, outdir: str | None = None) -> Workflow:
        """Read a saved file; ``input`` and ``outdir`` replace the saved paths (a colleague's machine)."""
        path = Path(path)
        data = json.loads(path.read_text()) if path.suffix == ".json" else yaml.safe_load(path.read_text())
        if not isinstance(data, dict):
            raise ValueError(f"{path}: not a workflow file")
        if data.get("format", FORMAT_VERSION) != FORMAT_VERSION:
            raise ValueError(
                f"{path}: format {data.get('format')} is not supported (want {FORMAT_VERSION})")
        wf = cls.model_validate(data)
        if input is not None:
            wf.settings.input = input
            if not wf.verify_input():
                raise InputMismatchError(f"{input}: contents differ from the fingerprint saved in {path}")
        if outdir is not None:
            wf.settings.outdir = outdir
        return wf
