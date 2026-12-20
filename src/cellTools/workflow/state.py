"""The workflow document: parameters of every phase, runs, phase status and the decision log.

Phases run in the order of the modality's profile (``profile.phases``); what a phase needs locked, and what goes
stale when it is reopened, follows ``profile.deps``, so ``umap`` (display only) never blocks ``cluster``. A phase is ``open`` (editable), ``locked`` (read-only; its
output is the input of what follows) or ``stale`` (an earlier phase was reopened, so it was
computed from different input). A phase can only be locked after a run with its current
parameters (``mark_run`` stores a hash of them and of everything upstream). Reopening is allowed
but explicit: later phases become stale and the action goes to the decision log, so a saved file
shows the path taken. An optional phase (``profile.optional``, for RNA ``doublets``) is skipped while its ``enabled`` is false
and does not have to be locked. A saved file without ``modality`` is an RNA workflow.

``auto`` values stay as the user's intent in the parameters, and the run hash is made of that
intent plus everything upstream: an auto is re-derived exactly when something it depends on
changes (an upstream parameter, the seed, the input), never when a later phase is edited. What the
tools resolved it to is kept per run in ``runs[phase].resolved``.
"""
from __future__ import annotations

import datetime as dt
import functools
import hashlib
import json
import os
from pathlib import Path
from typing import Any, ClassVar, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator

from cellTools.workflow import profile as profiles
from cellTools.workflow.fingerprint import file_fingerprint
from cellTools.workflow.schema import Explore, Settings, field_meta

Status = Literal["open", "locked", "stale"]
FORMAT_VERSION = 2


def _plain(value: Any) -> Any:
    """JSON default for the parameter hash: a nested model (a contrast) by its fields."""
    if isinstance(value, BaseModel):
        return value.model_dump(mode="json")
    return str(value)


class PhaseLockedError(ValueError):
    """Raised when parameters of a locked phase are edited."""


class InputMismatchError(ValueError):
    """The input file's contents differ from the fingerprint stored in the workflow."""


class Decision(BaseModel):
    time: str
    phase: str
    action: Literal["lock", "reopen", "set", "run", "fingerprint"]
    detail: dict[str, Any] = Field(default_factory=dict)


class RunRecord(BaseModel):
    """A finished run of one phase: what it ran with and what it produced."""

    params_hash: str
    output: str
    finished: str
    resolved: dict[str, Any] = Field(default_factory=dict)


def _file_state(path: str | None) -> dict[str, Any] | None:
    """A file parameter in the run hash: its absolute path, and the sha256 and size of its content as read
    now. A content change moves the hash; a touch does not. A missing file hashes as missing. A directory (a Zarr
    store) hashes its file names and sizes."""
    if path is None:
        return None
    p = os.path.abspath(path)
    if path and os.path.isdir(p):
        h = hashlib.sha256()
        for root, dirs, files in sorted(os.walk(p)):
            dirs.sort()
            for f in sorted(files):
                h.update(f"{os.path.relpath(os.path.join(root, f), p)}\0{os.path.getsize(os.path.join(root, f))}\0".encode())
        return {"path": p, "tree_sha256": h.hexdigest()}
    if not os.path.isfile(p):
        return {"path": p, "missing": True}
    st = os.stat(p)
    if st.st_size <= _HASH_ALWAYS_BYTES:
        sha, size = file_fingerprint(p)
    else:
        sha, size = _fingerprint_cached(p, st.st_mtime_ns, st.st_ctime_ns, st.st_size)
    return {"path": p, "sha256": sha, "bytes": size}


_HASH_ALWAYS_BYTES = 1 << 20  # metadata-sized files are re-hashed on every call: a stat key cannot see a same-size rewrite in the same fs timestamp tick


@functools.lru_cache(maxsize=64)
def _fingerprint_cached(path: str, mtime_ns: int, ctime_ns: int, size: int) -> tuple[str, int]:
    """Hash a file once per (path, mtime, ctime, size): the run hash is asked for on every state read, and the
    files are multi-GB fragments. ctime cannot be set from user space, so a file replaced with its mtime
    restored (cp -p, rsync -t, tar x, os.utime) still misses the cache. Only files above _HASH_ALWAYS_BYTES come here. Same staleness rule as the input check in ui/server/core.py."""
    return file_fingerprint(path)


def _now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


class Workflow(BaseModel):
    """The document every modality shares; a modality subclass adds one field per phase and sets ``profile``.

    ``Workflow(...)`` itself builds the subclass named by ``modality`` (default ``rna``), so ``Workflow()`` is an
    RNA workflow and ``Workflow(modality="atac")`` an ATAC one.
    """

    model_config = ConfigDict(extra="forbid")
    profile: ClassVar[profiles.Profile]

    format: int = FORMAT_VERSION
    modality: str = "rna"
    settings: Settings = Field(default_factory=Settings)
    explore: Explore = Field(default_factory=Explore)
    status: dict[str, Status] = Field(default_factory=dict)
    runs: dict[str, RunRecord] = Field(default_factory=dict)
    decisions: list[Decision] = Field(default_factory=list)
    tool_versions: dict[str, str] = Field(default_factory=dict)

    def __new__(cls, *args: Any, **kwargs: Any) -> Workflow:
        if cls is Workflow:
            cls = profiles.get(kwargs.get("modality", "rna")).workflow
        return super().__new__(cls)

    @model_validator(mode="after")
    def _fill_status(self) -> Workflow:
        for p in self.profile.phases:
            self.status.setdefault(p, "open")
        return self

    # ---- phases and their parameters ----------------------------------------------------
    def active(self, phase: str) -> bool:
        """False only for an optional phase (``profile.optional``) while it is switched off."""
        self._check(phase)
        return phase not in self.profile.optional or getattr(self, phase).enabled

    def upstream(self, phase: str) -> list[str]:
        """Active phases whose output ``phase`` reads, nearest first, through skipped ones."""
        self._check(phase)
        deps = self.profile.deps
        out: list[str] = []
        todo = list(deps[phase])
        while todo:
            p = todo.pop(0)
            if self.active(p):
                out.append(p)
            else:
                todo = list(deps[p]) + todo
        return out

    def ancestors(self, phase: str) -> list[str]:
        """Every active phase ``phase`` depends on, directly or not, in run order."""
        seen: set[str] = set()
        todo = self.upstream(phase)
        while todo:
            p = todo.pop()
            if p not in seen:
                seen.add(p)
                todo += self.upstream(p)
        return [p for p in self.profile.phases if p in seen]

    def tool_fields(self, phase: str) -> list[tuple[type, str, Any]]:
        """(model class, field name, value) of every parameter the tool of ``phase`` receives. A field with
        ``when=(other, value)`` is passed (and hashed) only while its sibling field equals ``value``."""
        out = []
        for owner, model_cls in self.profile.phase_models.items():
            model = getattr(self, owner)
            for name in model_cls.model_fields:
                meta = field_meta(model_cls, name)
                when = meta.get("when")
                if (meta.get("tool_phase") or owner) == phase and (when is None or getattr(model, when[0]) == when[1]):
                    out.append((model_cls, name, getattr(model, name)))
        return out

    def params_hash(self, phase: str) -> str:
        """Hash of the phase's parameters, the seed, the input and the hashes upstream of it."""
        self._check(phase)
        st = self.settings
        payload = {"phase": phase, "input": st.input_sha256 or st.input, "seed": st.seed,
                   "params": {n: _file_state(v) if field_meta(m, n).get("file") else v
                              for m, n, v in self.tool_fields(phase)},
                   "upstream": [self.params_hash(p) for p in self.upstream(phase)]}
        blob = json.dumps(payload, sort_keys=True, default=_plain)
        return hashlib.sha256(blob.encode()).hexdigest()[:16]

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
        self.runs[phase] = RunRecord(params_hash=self.params_hash(phase), output=output,
                                     finished=_now(), resolved=resolved or {})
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

    def lock(self, phase: str) -> None:
        """Freeze a phase: needs a run with its current parameters, and earlier phases locked."""
        self._check(phase)
        if not self.active(phase):
            raise ValueError(f"phase {phase!r} is switched off")
        for earlier in self.ancestors(phase):
            if self.status[earlier] != "locked":
                raise ValueError(f"lock {earlier!r} before {phase!r}")
        if not self.is_current(phase):
            raise ValueError(f"run {phase!r} with its current parameters before locking it")
        self.status[phase] = "locked"
        self._log(phase, "lock")

    def reopen(self, phase: str) -> list[str]:
        """Unlock a phase; later phases that were locked become stale. Returns those phases."""
        self._check(phase)
        self.status[phase] = "open"
        stale = [p for p in self.profile.phases if phase in self.ancestors(p) and self.status[p] == "locked"]
        for p in stale:
            self.status[p] = "stale"
        self._log(phase, "reopen", made_stale=stale)
        return stale

    def _check(self, phase: str) -> None:
        if phase not in self.profile.phases:
            raise ValueError(f"unknown phase {phase!r}; phases are {', '.join(self.profile.phases)}")

    # ---- files --------------------------------------------------------------------------
    def to_dict(self, shared: bool = False) -> dict:
        """The document as plain data; ``shared`` leaves out machine-specific settings (threads, verbosity)."""
        data = self.model_dump(mode="json")
        if shared:
            for k in ("threads", "verbosity"):
                data["settings"].pop(k, None)
        return data

    def save(self, path: str | Path) -> None:
        """Write the shareable form: JSON (``.json``) or YAML (anything else), without threads or verbosity."""
        path = Path(path)
        data = self.to_dict(shared=True)
        if path.suffix == ".json":
            path.write_text(json.dumps(data, indent=2) + "\n")
        else:
            path.write_text(yaml.safe_dump(data, sort_keys=False))

    @classmethod
    def load(cls, path: str | Path, *, input: str | None = None, outdir: str | None = None,
             check_outputs: bool = False) -> Workflow:
        """Read a saved file; ``input`` and ``outdir`` replace the saved paths (a colleague's machine).

        With ``check_outputs`` a run whose store is not on disk (a file loaded on another machine, or
        an outdir that was cleaned) is dropped: without its store it is not a run. A locked phase
        that loses its run becomes stale, and the decision log says which stores were missing.
        """
        path = Path(path)
        return cls.loads(path.read_text(), "json" if path.suffix == ".json" else "yaml", input=input,
                         outdir=outdir, check_outputs=check_outputs, source=str(path))

    @classmethod
    def loads(cls, text: str, fmt: str = "yaml", *, input: str | None = None, outdir: str | None = None,
              check_outputs: bool = False, source: str = "workflow file") -> Workflow:
        """``load`` for the text of a saved file (``fmt``: yaml or json); ``source`` names it in errors."""
        if fmt not in ("yaml", "json"):
            raise ValueError("format must be yaml or json")
        data = json.loads(text) if fmt == "json" else yaml.safe_load(text)
        if not isinstance(data, dict):
            raise ValueError(f"{source}: not a workflow file")
        if data.get("format", FORMAT_VERSION) != FORMAT_VERSION:
            raise ValueError(
                f"{source}: format {data.get('format')} is not supported (want {FORMAT_VERSION})")
        wf = profiles.get(data.get("modality", "rna")).workflow.model_validate(data)
        if input is not None:
            wf.settings.input = input
            if not wf.verify_input():
                raise InputMismatchError(f"{input}: contents differ from the fingerprint saved in {source}")
        if outdir is not None:
            wf.settings.outdir = outdir
        if check_outputs:
            wf.drop_missing_runs()
        return wf

    def drop_missing_runs(self) -> list[str]:
        """Forget runs whose output store is missing; returns the phases affected."""
        missing = [p for p, run in self.runs.items() if not Path(run.output).exists()]
        for p in missing:
            del self.runs[p]
            if self.status[p] == "locked":
                self.status[p] = "stale"
        if missing:
            self._log("input", "run", missing_outputs=missing)
        return missing
