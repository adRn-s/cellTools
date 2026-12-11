"""The workflow document: parameters of every phase, phase status and the decision log.

Phases run in order (qc, features, graph, cluster, umap). A phase is ``open`` (editable),
``locked`` (its parameters are read-only and its output is the input of the next phase) or
``stale`` (an earlier phase was reopened, so this one was computed from different input).
Reopening a phase is allowed but explicit: every later phase becomes stale and the
action goes to the decision log, so a saved file shows the path taken.
"""
from __future__ import annotations

import datetime as dt
import json
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field

from cellTools.workflow.schema import PHASES, QC, Cluster, Features, Graph, Settings, Umap

Status = Literal["open", "locked", "stale"]
FORMAT_VERSION = 1


class PhaseLockedError(ValueError):
    """Raised when parameters of a locked phase are edited."""


class Decision(BaseModel):
    time: str
    phase: str
    action: Literal["lock", "reopen", "set", "run"]
    detail: dict[str, Any] = Field(default_factory=dict)


class Workflow(BaseModel):
    model_config = ConfigDict(extra="forbid")

    format: int = FORMAT_VERSION
    settings: Settings = Field(default_factory=Settings)
    qc: QC = Field(default_factory=QC)
    features: Features = Field(default_factory=Features)
    graph: Graph = Field(default_factory=Graph)
    cluster: Cluster = Field(default_factory=Cluster)
    umap: Umap = Field(default_factory=Umap)
    status: dict[str, Status] = Field(default_factory=lambda: {p: "open" for p in PHASES})
    decisions: list[Decision] = Field(default_factory=list)
    tool_versions: dict[str, str] = Field(default_factory=dict)

    # ---- decisions -------------------------------------------------------------------
    def _log(self, phase: str, action: str, **detail: Any) -> None:
        now = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
        self.decisions.append(Decision(time=now, phase=phase, action=action, detail=detail))

    # ---- editing ---------------------------------------------------------------------
    def set(self, phase: str, **values: Any) -> None:
        """Change parameters of an open or stale phase; raises ``PhaseLockedError`` if locked."""
        self._check(phase)
        if self.status[phase] == "locked":
            raise PhaseLockedError(f"phase {phase!r} is locked; reopen it first")
        model = getattr(self, phase)
        for k, v in values.items():
            setattr(model, k, v)  # validate_assignment rejects unknown names and bad types
        self._log(phase, "set", **values)

    def lock(self, phase: str) -> None:
        """Freeze a phase. Every earlier phase must be locked already."""
        self._check(phase)
        for earlier in PHASES[: PHASES.index(phase)]:
            if self.status[earlier] != "locked":
                raise ValueError(f"lock {earlier!r} before {phase!r}")
        self.status[phase] = "locked"
        self._log(phase, "lock")

    def reopen(self, phase: str) -> list[str]:
        """Unlock a phase; later phases that were locked become stale. Returns those phases."""
        self._check(phase)
        self.status[phase] = "open"
        later = PHASES[PHASES.index(phase) + 1:]
        stale = [p for p in later if self.status[p] == "locked"]
        for p in stale:
            self.status[p] = "stale"
        self._log(phase, "reopen", made_stale=stale)
        return stale

    def _check(self, phase: str) -> None:
        if phase not in PHASES:
            raise ValueError(f"unknown phase {phase!r}; phases are {', '.join(PHASES)}")

    # ---- files -----------------------------------------------------------------------
    def to_dict(self) -> dict:
        return self.model_dump(mode="json")

    def save(self, path: str | Path) -> None:
        """Write JSON (``.json``) or YAML (anything else)."""
        path = Path(path)
        data = self.to_dict()
        if path.suffix == ".json":
            path.write_text(json.dumps(data, indent=2) + "\n")
        else:
            path.write_text(yaml.safe_dump(data, sort_keys=False))

    @classmethod
    def load(cls, path: str | Path) -> Workflow:
        path = Path(path)
        data = json.loads(path.read_text()) if path.suffix == ".json" else yaml.safe_load(path.read_text())
        if not isinstance(data, dict):
            raise ValueError(f"{path}: not a workflow file")
        if data.get("format", FORMAT_VERSION) != FORMAT_VERSION:
            raise ValueError(f"{path}: format {data.get('format')} is not supported (want {FORMAT_VERSION})")
        return cls.model_validate(data)
