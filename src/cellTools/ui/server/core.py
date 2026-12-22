"""The logic behind the endpoints, as plain functions on a ``Session`` (reusable as MCP tools).

Functions raise ``ApiError(status, message)``; the FastAPI layer only turns that into a response.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import re
import secrets
import sys
import threading
from pathlib import Path
from typing import Any, Mapping

import numpy as np
from pydantic import ValidationError

from cellTools.ui.server import cache, data, examples, rengine
from cellTools.ui.server.jobs import TERMINAL, BusyError, Job, JobRunner, Step
from cellTools.workflow import (
    InputMismatchError,
    PendingFlagError,
    PhaseLockedError,
    Stage,
    Workflow,
    build,
    build_explore,
    field_meta,
    get_profile,
    modality_names,
    script,
)
from cellTools.workflow.commands import build_qc_view
from cellTools.workflow.modalities.rna import QC_VIEW_STORE
from cellTools.workflow.schema import STATUS_LABELS, ClusterExplore, Settings
from cellTools.workflow.state import Decision

EDITABLE_SETTINGS = ("seed", "threads", "verbosity")
EXPLORE_STORE = "explore/cluster_sweep.zarr"
QC_VIEW_MANIFEST = "explore/qc_view.json"


class ApiError(Exception):
    def __init__(self, status: int, message: str):
        super().__init__(message)
        self.status, self.message = status, message


CURRENT_FILE = "current.json"  # shared sessions: the dataset in use (modality, input, folder)


class Session:
    """The workflow being edited, its job runner and the autosave target.

    ``home`` set: one of several browser sessions of a server (``sessions.Registry``). The cache and the
    example downloads then live in ``home``, shared by all sessions; ``sid`` owns this session's jobs."""

    def __init__(self, workflow: Workflow | None, runner: JobRunner | None = None, autosave: bool = True,
                 cache_limit_gb: float = cache.DEFAULT_LIMIT_GB, outdir: str | Path | None = None,
                 threads: int | None = None, *, sid: str | None = None, home: str | Path | None = None):
        # workflow None: no modality chosen yet (cellStudio started without --input); start_session sets it
        self.workflow = workflow
        self.start_outdir, self.start_threads = outdir, threads
        self.runner = runner or JobRunner()
        self.autosave_enabled = autosave
        self.cache_limit = int(cache_limit_gb * 1e9)  # bytes; 0 = no cache
        self.lock = threading.RLock()
        self._input_cache: tuple[tuple, bool] | None = None
        self.downloads: dict[str, dict[str, Any]] = {}  # example id -> state of its download
        self.sid = sid
        self.home = Path(home) if home else None

    @property
    def shared(self) -> bool:
        """One session among several: cache and examples are shared, paths come from the server."""
        return self.home is not None

    @property
    def cache_home(self) -> Path:
        """The directory whose ``cache/`` holds the results."""
        return self.home or self.outdir

    @property
    def data_dir(self) -> Path:
        """Where the examples are downloaded."""
        return self.home or self.outdir

    @property
    def outdir(self) -> Path:
        return Path(self.workflow.settings.outdir if self.workflow else self.start_outdir)

    def dataset_dir(self, modality: str, input: str) -> Path:
        """Shared: the folder of one dataset in this session's folder (``start_outdir``). Named by the
        modality and the input's path, so it needs no fingerprint of a large file; the cache keys hold
        the input's contents."""
        key = hashlib.sha256(f"{modality}\0{Path(input).resolve()}".encode()).hexdigest()[:16]
        return Path(self.start_outdir) / key

    def remember_dataset(self) -> None:
        """Shared: write which dataset is current (``current.json``), read when the session is opened again."""
        if not self.shared or self.workflow is None:
            return
        s = self.workflow.settings
        path = Path(self.start_outdir) / CURRENT_FILE
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(dict(modality=self.workflow.modality, input=s.input, dataset=Path(s.outdir).name)))
            os.replace(tmp, path)
        except OSError:
            pass

    def autosave(self) -> str | None:
        """Write ``<outdir>/workflow.yaml``; returns an error message instead of raising."""
        if not self.autosave_enabled or not self.workflow.settings.outdir:
            return None
        try:
            self.outdir.mkdir(parents=True, exist_ok=True)
            self.workflow.save(self.outdir / "workflow.yaml")
        except OSError as e:
            return f"autosave failed: {e}"
        if self.shared and not (Path(self.start_outdir) / CURRENT_FILE).is_file():
            self.remember_dataset()  # a session that started on the server's input: keep it even if --input changes
        return None

    def input_ok(self) -> bool:
        """The input exists and (if a fingerprint was taken) still has it; cached per mtime, ctime and size."""
        s = self.workflow.settings
        p = Path(s.input)
        if not s.input or not p.is_file():
            return False
        if not s.input_sha256:
            return True
        st = p.stat()
        key = (s.input, st.st_mtime_ns, st.st_ctime_ns, st.st_size, s.input_sha256)
        if self._input_cache is None or self._input_cache[0] != key:
            self._input_cache = (key, self.workflow.verify_input())
        return self._input_cache[1]


# ---- locations ---------------------------------------------------------------------------------
def store_path(session: Session, phase: str) -> Path:
    return session.outdir / session.workflow.profile.stores[phase]


def decision_lines(d: dict) -> list[str]:
    """The log lines that say what a tool decided: resolved values with their rule, counts, warnings."""
    def fmt(v: Any) -> str:
        return json.dumps(v, separators=(",", ":")) if isinstance(v, (dict, list)) else str(v)
    rules = d.get("rules") or {}
    lines = [f"resolved {k} = {fmt(v)}" + (f"  ({rules[k]})" if rules.get(k) else "")
             for k, v in (d.get("resolved") or {}).items()]
    lines += [f"{k}: {fmt(v)}" for k, v in (d.get("counts") or {}).items()]
    lines += [f"warning: {w}" for w in d.get("warnings") or []]
    return lines


def phase_decisions(session: Session, phase: str, since: float | None = None) -> dict | None:
    """decisions.json of the phase's tool; with ``since`` only if written after that time."""
    profile = session.workflow.profile
    tool = profile.tools.get(phase)
    if tool is None or phase not in profile.stores:
        return None
    path = data.sidecar_path(store_path(session, phase), tool)
    if since is not None and (not path.is_file() or path.stat().st_mtime < since - 1):
        return None
    return data.read_decisions(store_path(session, phase), tool)


# ---- state -------------------------------------------------------------------------------------
def make_workflow(input: str, outdir: str, workflow: str | None = None, modality: str | None = None) -> Workflow:
    """The starting workflow: a given file, else the autosave in ``outdir``, else a new one of ``modality``.
    A saved file of another modality is an error: one outdir holds one analysis."""
    input, outdir = str(Path(input).resolve()), str(Path(outdir).resolve())
    saved = Path(workflow) if workflow else Path(outdir) / "workflow.yaml"
    if workflow or saved.is_file():
        wf = Workflow.load(saved, input=input, outdir=outdir, check_outputs=True)
        if modality and wf.modality != modality:
            raise ValueError(f"{saved} is a {wf.modality} workflow, not {modality}: use another --outdir")
        print(f"cellStudio: workflow read from {saved}", file=sys.stderr)
        for entry in wf.decisions[-1:]:
            if entry.detail.get("missing_outputs"):
                print(f"cellStudio: no stored output for {', '.join(entry.detail['missing_outputs'])}: "
                      "those phases must be run again", file=sys.stderr)
        return wf
    wf = Workflow(modality=modality or "rna")
    wf.settings.input, wf.settings.outdir = input, outdir
    return wf


def session_info(session: Session) -> dict[str, Any]:
    """What the landing screen needs: the modality in use (None before the pick) and the choices."""
    wf = session.workflow
    profiles = [get_profile(n) for n in modality_names()]
    return dict(
        modality=wf.modality if wf else None, outdir=str(session.outdir) if session.outdir else None,
        shared=session.shared,
        modalities=[dict(name=p.name, label=p.label, summary=p.summary, input_label=p.input_label,
                         input_suffixes=list(p.input_suffixes)) for p in profiles])


def start_session(session: Session, modality: str, input: str) -> dict[str, Any]:
    """Pick the modality and the input once; the workflow starts here. A second call is a 409."""
    with session.lock:
        if session.workflow is not None and not session.shared:
            raise ApiError(409, f"this session already runs a {session.workflow.modality} workflow: "
                                "restart cellStudio to change the modality")
        if session.workflow is not None:  # shared: switch datasets; the old folder stays as it is
            _check_idle(session)
        if modality not in modality_names():
            raise ApiError(422, f"unknown modality {modality!r}; modalities are {', '.join(modality_names())}")
        profile = get_profile(modality)
        path = Path(input).expanduser()
        if not path.is_file():
            raise ApiError(422, f"{input}: no such file")
        if not str(path).endswith(tuple(profile.input_suffixes)):
            raise ApiError(422, f"{path.name}: {profile.input_label} must end in {' or '.join(profile.input_suffixes)}")
        try:
            outdir = session.dataset_dir(modality, str(path)) if session.shared else session.outdir
            wf = make_workflow(str(path), str(outdir), modality=modality)
        except InputMismatchError as e:
            raise ApiError(409, str(e)) from e
        except ValueError as e:
            raise ApiError(409, str(e)) from e
        if session.start_threads:
            wf.settings.threads = session.start_threads
        session.workflow = wf
        session._input_cache = None
        session.autosave()
        session.remember_dataset()
        return dict(session_info(session), workflow=workflow_state(session))


def example_list(session: Session) -> list[dict[str, Any]]:
    """The CELLxGENE catalog with, per dataset, the bytes on disk, the state of its download and its file paths."""
    out = []
    for e in examples.catalog():
        total = sum(f["bytes"] for f in e["files"].values())
        have = sum(examples.status(session.data_dir, e).values())
        cur = session.downloads.get(e["id"])
        state = cur["state"] if cur else ("ready" if examples.prepared(session.data_dir, e) else "idle")
        out.append(dict(e, total_bytes=total, done_bytes=cur.get("done_bytes", have) if state == "downloading" else have,
                        state=state, error=cur and cur.get("error"), paths=examples.paths(session.data_dir, e)))
    return out


def example_download(session: Session, dataset_id: str) -> dict[str, Any]:
    """Download one example and call its peaks, in a thread. Running ones are left alone; finished steps are skipped."""
    entry = examples.find(dataset_id)
    if entry is None:
        raise ApiError(404, f"unknown example {dataset_id!r}")
    with session.lock:
        cur = session.downloads.get(dataset_id)
        if cur and cur["state"] in ("downloading", "peaks"):
            return cur
        state = session.downloads[dataset_id] = dict(state="downloading", error=None)

    def work():
        try:
            examples.download(session.data_dir, entry, lambda done, total: state.update(done_bytes=done))
            state["state"] = "peaks"
            examples.prepare(session.data_dir, entry, session.start_threads)
            state["state"] = "ready"
        except Exception as e:  # noqa: BLE001 (any failure is shown to the user; finished steps are kept for a retry)
            state.update(state="error", error=f"{type(e).__name__}: {e}")

    threading.Thread(target=work, daemon=True, name=f"example-{dataset_id}").start()
    return state


def schema_info(wf: Workflow) -> dict[str, Any]:
    profile = wf.profile
    fields: dict[str, list[dict]] = {}
    for phase, model in profile.phase_models.items():
        fields[phase] = [dict(name=n, default=f.default, **field_meta(model, n)) for n, f in model.model_fields.items()]
    fields["explore.cluster"] = [dict(name=n, default=f.default, **field_meta(ClusterExplore, n))
                                 for n, f in ClusterExplore.model_fields.items()]
    fields["settings"] = [dict(name=n, default=f.default, **field_meta(Settings, n)) for n, f in Settings.model_fields.items()]
    return dict(schema=type(wf).model_json_schema(), fields=fields, phases=list(profile.phases),
                titles=profile.titles, blurbs=profile.blurbs,
                modality=profile.name, status_labels=STATUS_LABELS, editable_settings=list(EDITABLE_SETTINGS))


def workflow_state(session: Session) -> dict[str, Any]:
    with session.lock:
        wf = session.workflow
        PHASES, TOOLS = wf.profile.phases, wf.profile.tools
        doc = wf.to_dict()
        warnings: dict[str, list[str]] = {}
        tool_decisions: dict[str, Any] = {}
        for phase in wf.runs:
            d = phase_decisions(session, phase)
            if d is None:
                if TOOLS.get(phase):  # umap has no decisions.json by design
                    warnings[phase] = [f"{TOOLS[phase]} wrote no decisions.json: resolved values unknown"]
                continue
            tool_decisions[phase] = d
            if d.get("warnings"):
                warnings[phase] = [str(w) for w in d["warnings"]]
        return dict(
            parameters={p: doc[p] for p in PHASES}, settings=doc["settings"], explore=doc["explore"],
            status=doc["status"], runs=doc["runs"], decisions=doc["decisions"],
            is_current={p: wf.is_current(p) for p in PHASES}, active={p: wf.active(p) for p in PHASES},
            input_ok=session.input_ok(), tool_decisions=tool_decisions, warnings=warnings,
            tool_versions=doc["tool_versions"], cache=cache_state(session), qc_view=qc_view_state(session),
            running_job=(j := session.runner.active(session.sid)) and j.id)


def cache_state(session: Session) -> dict[str, Any]:
    """Size of the cache and, per phase (and the sweep), whether a result for the present parameters is in it."""
    wf = session.workflow
    names = [p for p in wf.profile.phases if p in wf.profile.stores] + [cache.EXPLORE]
    if not wf.settings.outdir:
        return dict(enabled=session.cache_limit > 0, limit_bytes=session.cache_limit, entries=0, bytes=0,
                    in_use_bytes=0, hit=dict.fromkeys(names, False))
    hit = {n: session.cache_limit > 0 and (n == cache.EXPLORE or wf.active(n)) and cache.usable(wf, n)
           and cache.has(session.cache_home, n, cache.key(wf, n, session.runner.env)) for n in names}
    with cache.LOCK:
        return dict(cache.info(session.cache_home, session.cache_limit), hit=hit, shared=session.shared)


def clear_cache(session: Session) -> dict[str, Any]:
    with session.lock:
        _check_idle(session)
        if session.shared:
            raise ApiError(409, "the cache is shared by everyone on this server; it empties itself "
                                "(results unused for 30 days, oldest first above the size limit)")
        if session.workflow.settings.outdir:
            with cache.LOCK:
                cache.clear(session.outdir)
        return workflow_state(session)


def _check_idle(session: Session) -> None:
    if session.runner.busy(session.sid):
        raise ApiError(409, "a job is running; wait for it or cancel it")


def set_params(session: Session, phase: str, values: dict[str, Any]) -> dict[str, Any]:
    with session.lock:
        wf = session.workflow
        _check_idle(session)
        if phase == "settings":
            bad = [k for k in values if k not in EDITABLE_SETTINGS]
            if bad:
                raise ApiError(422, f"settings {bad} cannot be changed here (editable: {', '.join(EDITABLE_SETTINGS)})")
            if values.get("seed") == "random":   # draw here: the workflow keeps a concrete, replayable integer
                values = {**values, "seed": secrets.randbits(32)}
            _validate(wf.settings, values)
            for k, v in values.items():
                setattr(wf.settings, k, v)
        elif phase == "explore":
            _validate(wf.explore.cluster, values)
            for k, v in values.items():
                setattr(wf.explore.cluster, k, v)
        elif phase in wf.profile.phases:
            _validate(getattr(wf, phase), values)
            if phase == "markers":
                _check_markers_put(session, type(wf.markers).model_validate({**wf.markers.model_dump(), **values}))
            try:
                wf.set(phase, **values)
            except PhaseLockedError as e:
                raise ApiError(409, str(e)) from e
        else:
            raise ApiError(404, f"unknown phase {phase!r}")
        session.autosave()
        return workflow_state(session)


def _validate(model: Any, values: dict[str, Any]) -> None:
    """Check ``values`` against the model without touching it (so a bad one changes nothing)."""
    try:
        type(model).model_validate({**model.model_dump(), **values})
    except ValidationError as e:
        raise ApiError(422, "; ".join(f"{'.'.join(map(str, x['loc']))}: {x['msg']}" for x in e.errors())) from e


MAX_WORKFLOW_BYTES = 256 * 1024   # a workflow file is a few KB; an uploaded one is bounded


def load_workflow(session: Session, path: str | None = None, input: str | None = None,
                  outdir: str | None = None, content: str | None = None,
                  fmt: str | None = None) -> dict[str, Any]:
    """Replace the workflow by a saved file: a server-side ``path``, or the ``content`` of a file read in the
    browser (``fmt``: yaml or json). Same checks for both: the input's fingerprint (409), runs whose store
    is missing are dropped, a bad file is a 422."""
    if (path is None) == (content is None):
        raise ApiError(422, "give either path or content")
    if content is not None:
        if len(content.encode()) > MAX_WORKFLOW_BYTES:
            raise ApiError(413, f"workflow file larger than {MAX_WORKFLOW_BYTES // 1024} KiB")
        if fmt not in ("yaml", "json"):
            raise ApiError(422, "format must be yaml or json")
    name = path if content is None else "uploaded file"
    with session.lock:
        _check_idle(session)
        old = session.workflow.settings
        want = dict(input=input or old.input or None, outdir=outdir or old.outdir or None, check_outputs=True)
        if session.shared and outdir:
            raise ApiError(422, "on this server the results of each dataset have their own folder: leave outdir out")
        try:
            if session.shared:  # the folder of the file's modality and the input
                text = Path(path).read_text() if content is None else content
                kind = ("json" if str(path).endswith(".json") else "yaml") if content is None else fmt
                peek = Workflow.loads(text, kind, source=name)
                want["outdir"] = str(session.dataset_dir(peek.modality, want["input"] or peek.settings.input))
            wf = Workflow.load(path, **want) if content is None else Workflow.loads(content, fmt, source=name, **want)
        except InputMismatchError as e:
            raise ApiError(409, str(e)) from e
        except FileNotFoundError as e:
            raise ApiError(404, f"{path}: no such file") from e
        except Exception as e:  # noqa: BLE001 - bad format, schema or YAML errors
            raise ApiError(422, f"{name}: {e}") from e
        wf.settings.threads, wf.settings.verbosity = old.threads, old.verbosity
        session.workflow = wf
        session._input_cache = None
        session.autosave()
        session.remember_dataset()
        return workflow_state(session)


def save_text(session: Session, fmt: str) -> tuple[str, str]:
    """(text, media type) of the shareable file."""
    import yaml
    with session.lock:
        doc = session.workflow.to_dict(shared=True)
    if fmt == "json":
        return json.dumps(doc, indent=2) + "\n", "application/json"
    if fmt == "yaml":
        return yaml.safe_dump(doc, sort_keys=False), "application/yaml"
    raise ApiError(422, "fmt must be yaml or json")


def export_script(session: Session) -> str:
    with session.lock:
        try:
            return script(session.workflow)
        except (PendingFlagError, ValueError) as e:
            raise ApiError(422, str(e)) from e


def _check_not_running(session: Session, phase: str, *, upstream: bool) -> None:
    """Lock/reopen need not wait for an unrelated job. Refuse when the running job is ``phase`` itself,
    or, for a reopen (``upstream``), when it reads ``phase`` (``phase`` is one of its ancestors)."""
    job = session.runner.active(session.sid)
    if job is None:
        return
    if job.phase in session.workflow.profile.phases:
        related = [job.phase] + (session.workflow.ancestors(job.phase) if upstream else [])
        if phase not in related:
            return
    raise ApiError(409, f"a {job.phase or job.kind} job is running and uses phase {phase!r}; wait for it or cancel it")


def lock_phase(session: Session, phase: str) -> dict[str, Any]:
    with session.lock:
        _check_phase(session, phase)
        _check_not_running(session, phase, upstream=False)
        try:
            session.workflow.lock(phase)
        except ValueError as e:
            raise ApiError(409, str(e)) from e
        session.autosave()
        return workflow_state(session)


def reopen_phase(session: Session, phase: str) -> dict[str, Any]:
    with session.lock:
        _check_phase(session, phase)
        _check_not_running(session, phase, upstream=True)
        session.workflow.reopen(phase)
        session.autosave()
        return workflow_state(session)


def _check_phase(session: Session, phase: str) -> None:
    phases = session.workflow.profile.phases
    if phase not in phases:
        raise ApiError(404, f"unknown phase {phase!r}; phases are {', '.join(phases)}")


# ---- jobs --------------------------------------------------------------------------------------
def _steps(stage: Stage) -> list[Step]:
    """The commands of a stage: its ``pre`` commands, the ``cp -rL`` of a copy_from stage (replacing an old copy),
    then the tool. ``-L``: the source store may be a symlink into the cache."""
    def interp(argv: list[str]) -> list[str]:  # "python3" runs with the interpreter that runs the server
        return [sys.executable, *argv[1:]] if argv and argv[0] == "python3" else list(argv)

    steps = [Step(interp(argv)) for argv in stage.pre]
    if stage.copy_from:
        steps.append(Step(["cp", "-rL", stage.copy_from, stage.output], replace=stage.output))
    steps.append(Step(interp(stage.argv)))
    return steps


def log_path(session: Session, phase: str) -> Path:
    """Output of the last job of a phase (run or sweep): it survives a page reload and a server restart."""
    return session.outdir / "logs" / f"{phase}.log"


def phase_log(session: Session, phase: str) -> str:
    if phase not in session.workflow.profile.phases:
        raise ApiError(404, f"no phase {phase!r}")
    path = log_path(session, phase)
    if not session.workflow.settings.outdir or not path.is_file():
        raise ApiError(404, f"no log yet for {phase}")
    return path.read_text(errors="replace")


def _submit(session: Session, kind: str, phase: str | None, steps: list[Step], on_success=None) -> Job:
    try:
        return session.runner.submit(kind, phase, steps, on_success, log_path(session, phase) if phase else None,
                                     owner=session.sid)
    except BusyError as e:
        raise ApiError(409, str(e)) from e


def _record_versions(wf: Workflow, phases: list[str]) -> None:
    """Keep the versions the saved file was produced with. The Rust tools carry no version of their own
    (their crate is 0.0.0), so ``cellTools`` is the package built from the same tree as the binaries."""
    from importlib import metadata

    def version(name: str) -> str | None:
        try:
            return metadata.version(name)
        except metadata.PackageNotFoundError:
            return None

    wf.tool_versions["cellTools"] = version("cellTools") or "unknown"
    if "umap" in phases and wf.umap.engine == "umap-learn" and (v := version("umap-learn")):
        wf.tool_versions["umap-learn"] = v


def _cache_plan(session: Session, name: str) -> tuple[str | None, Path | None]:
    """(key, entry) of the result for the present parameters; (None, None) when the cache is off or what the
    phase builds on is not current (such a result could not be told apart by its key)."""
    wf = session.workflow
    if session.cache_limit <= 0 or not cache.usable(wf, name):
        return None, None
    k = cache.key(wf, name, session.runner.env)
    with cache.LOCK:
        return k, cache.lookup(session.cache_home, name, k)


def _link_hit(session: Session, job: Job, name: str, k: str | None, entry: Path, out: Path) -> None:
    """Link the entry found when the job was submitted. A queued job may wait while other sessions' runs
    evict entries, so it is looked up again."""
    with cache.LOCK:
        if cache.lookup(session.cache_home, name, k) is None:
            raise RuntimeError(f"cache entry {k} was removed while the job waited; run the phase again")
        job.log(f"cache hit: {k} (computed {cache.created(entry)})")
        cache.link(entry, out)


def _store(session: Session, job: Job, name: str, k: str | None, out: Path) -> None:
    """Keep a fresh result in the cache. The result is already valid where it is, so a failure only costs the reuse."""
    if not out.exists():
        return
    try:
        with cache.LOCK:
            cache.store(session.cache_home, name, k, out, session.cache_limit)
        job.log(f"cache: stored {k}")
    except OSError as e:
        job.log(f"warning: cache store failed: {e}")


def _metadata(session: Session, wf: Workflow) -> data.Metadata | None:
    """The markers metadata file, parsed and checked against the cluster store (rules 1 and 4); None when
    unset. MetadataError when unusable."""
    if wf.markers.metadata is None:
        return None
    meta = data.read_metadata(os.path.abspath(wf.markers.metadata))
    store = store_path(session, "cluster")
    if store.is_dir():
        data.check_clash(store, meta)
        data.check_coverage(store, meta)
    return meta


def _check_markers_put(session: Session, m: Any) -> None:
    """PUT checks (422): the metadata file is readable and well formed; the groupby, within and sample columns
    it names are usable (at most META_MAX_DISTINCT values); no header repeats a store column."""
    try:
        meta = data.read_metadata(os.path.abspath(m.metadata)) if m.metadata is not None else None
        if meta is not None:
            for name in {m.groupby, *(c.within.column for c in m.contrasts if c.within is not None)}:
                if name in meta.values and meta.distinct[name] > data.META_MAX_DISTINCT:
                    raise data.MetadataError(f"{name!r} has {meta.distinct[name]} distinct values "
                                             f"(more than {data.META_MAX_DISTINCT}): it cannot be used")
        store = store_path(session, "cluster")
        if store.is_dir():
            if meta is not None:
                data.check_clash(store, meta)
                data.check_coverage(store, meta)
            if m.test == "pseudobulk":
                _column_codes(store, m.sample, meta)
    except (data.MetadataError, data.DataNotFound) as e:
        raise ApiError(422, str(e)) from e


def _column_codes(store: Path, name: str, meta: data.Metadata | None) -> tuple[np.ndarray, list[str]]:
    codes, cats = data.group_codes(store, name, meta)
    if len(cats) > data.META_MAX_DISTINCT:
        raise data.MetadataError(f"{name!r} has {len(cats)} distinct values "
                                 f"(more than {data.META_MAX_DISTINCT}): it cannot be used")
    return codes, cats


def _check_contrasts(session: Session, wf: Workflow) -> None:
    """Run-time check (409 for metadata or sample against the store, 422 for a contrast naming a group or
    within id the data lacks, a within subset that leaves a side empty, or a pseudobulk side with fewer than
    3 samples of at least ``min_cells`` cells: the tool's own refusal, checked first)."""
    m = wf.markers
    store = store_path(session, "cluster")
    try:
        meta = _metadata(session, wf)
        codes, cats = _column_codes(store, m.groupby, meta)
        within: dict[str, tuple[np.ndarray, list[str]]] = {}
        for c in m.contrasts:
            if c.within is not None and c.within.column not in within:
                within[c.within.column] = _column_codes(store, c.within.column, meta)
        samples = _column_codes(store, m.sample, meta) if m.test == "pseudobulk" else None
    except (data.DataNotFound, data.MetadataError) as e:
        raise ApiError(409, str(e)) from e
    have = f"{cats[0]} to {cats[-1]}" if cats else "none"
    for i, c in enumerate(m.contrasts, 1):
        names = ("+".join(c.a), "rest" if c.b == "rest" else "+".join(c.b))
        label = f"{names[0]} vs {names[1]}"
        for g in [*c.a, *([] if c.b == "rest" else c.b)]:
            if g not in cats:
                raise ApiError(422, f"contrast {i} ({label}): group '{g}' does not exist in '{m.groupby}' "
                                    f"(have: {have})")
        a_idx = [cats.index(g) for g in c.a]
        b_idx = [k for k in range(len(cats)) if k not in a_idx] if c.b == "rest" else [cats.index(g) for g in c.b]
        keep = None  # None: every cell of the store
        if c.within is not None:
            col, ids = c.within.column, c.within.ids
            wcodes, wcats = within[col]
            label = f"{label} in {col}={'+'.join(ids)}"
            for x in ids:
                if x not in wcats:
                    raise ApiError(422, f"contrast {i} ({label}): id '{x}' does not exist in '{col}' "
                                        f"(have: {wcats[0]} to {wcats[-1]})")
            keep = np.isin(wcodes, [wcats.index(x) for x in ids])
            for side, idx in ((names[0], a_idx), (names[1], b_idx)):
                if not np.any(keep & np.isin(codes, idx)):
                    raise ApiError(422, f"contrast {i} ({label}): no cells of {side} inside {col}={'+'.join(ids)}")
        if samples is not None:
            scodes, scats = samples
            kept = []
            for idx in (a_idx, b_idx):
                sel = np.isin(codes, idx) if keep is None else keep & np.isin(codes, idx)
                per_sample = np.bincount(scodes[sel], minlength=len(scats) + 1)[:len(scats)]
                kept.append(int(np.count_nonzero(per_sample >= m.min_cells)))
            if min(kept) < 3:
                raise ApiError(422, f"contrast {i} ({label}): pseudobulk needs at least 3 samples per side "
                                    f"(a: {kept[0]}, b: {kept[1]})")


def run_phase(session: Session, phase: str) -> Job:
    with session.lock:
        wf = session.workflow
        _check_phase(session, phase)
        _check_idle(session)
        if wf.status[phase] == "locked":
            raise ApiError(409, f"phase {phase!r} is locked; reopen it first")
        if not wf.active(phase):
            raise ApiError(409, f"phase {phase!r} is switched off")
        for up in wf.upstream(phase):
            if up not in wf.runs:
                raise ApiError(409, f"run {up!r} before {phase!r}")
        if not session.input_ok():
            raise ApiError(409, f"input {wf.settings.input!r} is missing or differs from its fingerprint")
        if phase == "markers":
            if (text := rengine.missing(wf.markers.test)) is not None:
                raise ApiError(409, text)
            _check_contrasts(session, wf)
        try:
            stages = build(wf, (phase,))
        except (PendingFlagError, ValueError) as e:
            raise ApiError(422, str(e)) from e
        if not stages:
            raise ApiError(501, f"phase {phase!r} has no command to run here")
        out = Path(stages[0].output)
        out.parent.mkdir(parents=True, exist_ok=True)
        if not session.shared:  # shared: another session's job may be storing (swept at server start)
            cache.sweep_tmp(session.outdir)
        k, entry = _cache_plan(session, phase)
        if entry is None:
            for st in stages:
                cache.detach(Path(st.output))
        steps = [] if entry else [s for st in stages for s in _steps(st)]

        def finish(job: Job) -> None:
            with session.lock:
                if entry is not None:
                    _link_hit(session, job, phase, k, entry, out)
                for st in stages:
                    d = phase_decisions(session, st.phase, since=None if entry else job.started_ts)
                    if d is None and wf.profile.tools.get(st.phase):
                        job.log(f"warning: {wf.profile.tools.get(st.phase)} wrote no decisions.json; resolved values unknown")
                    elif d:
                        job.log(f"-- {wf.profile.tools[st.phase]}: what it decided --")
                        for line in decision_lines(d):
                            job.log(line)
                    resolved = (d or {}).get("resolved") or {}
                    wf.mark_run(st.phase, st.output, resolved)
                if k and entry is None:
                    _store(session, job, phase, k, out)
                _record_versions(wf, [st.phase for st in stages])
                msg = session.autosave()
                if msg:
                    job.log(f"warning: {msg}")

        return _submit(session, "run", phase, steps, finish)


def explore_cluster(session: Session) -> Job:
    with session.lock:
        wf = session.workflow
        _check_idle(session)
        if "graph" not in wf.runs:
            raise ApiError(409, "run 'graph' before exploring clustering")
        try:
            stage = build_explore(wf, "cluster")
        except (PendingFlagError, ValueError) as e:
            raise ApiError(422, str(e)) from e
        out = Path(stage.output)
        out.parent.mkdir(parents=True, exist_ok=True)
        if not session.shared:  # shared: another session's job may be storing (swept at server start)
            cache.sweep_tmp(session.outdir)
        k, entry = _cache_plan(session, cache.EXPLORE)
        if entry is None:
            cache.detach(out)

        def finish(job: Job) -> None:
            with session.lock:
                if entry is not None:
                    _link_hit(session, job, cache.EXPLORE, k, entry, out)
                else:
                    _store(session, job, cache.EXPLORE, k, out)

        return _submit(session, "explore", "cluster", [] if entry else _steps(stage), finish if k else None)


def _layout_key(wf: Workflow) -> dict[str, Any]:
    """What the all-cells layout depends on: the input file and the seed (not the gates, features or graph)."""
    s = wf.settings
    try:
        st = Path(s.input).stat()
        size, mtime = st.st_size, st.st_mtime_ns
    except OSError:
        size = mtime = None
    return dict(input=s.input, size=size, mtime_ns=mtime, seed=s.seed)


def qc_view_state(session: Session) -> dict[str, Any] | None:
    """None until the QC screen's layout was computed; ``current`` is False when input or seed changed since."""
    if not session.workflow.settings.outdir:
        return None
    try:
        m = json.loads((session.outdir / QC_VIEW_MANIFEST).read_text())
        return dict(finished=m["finished"], current=m["key"] == _layout_key(session.workflow))
    except (OSError, ValueError, KeyError):
        return None


def explore_qc(session: Session) -> Job:
    """Lay out all cells (QC with every gate off, PCA, umap-learn) under explore/; the analysis is untouched."""
    with session.lock:
        wf = session.workflow
        _check_idle(session)
        if "qc" not in wf.runs:
            raise ApiError(409, "run 'qc' first: the view colours the cells by its gates")
        if not session.input_ok():
            raise ApiError(409, "the input file is missing or changed")
        try:
            stages = build_qc_view(wf)
        except ValueError as e:
            raise ApiError(422, str(e)) from e
        manifest = session.outdir / QC_VIEW_MANIFEST
        manifest.parent.mkdir(parents=True, exist_ok=True)
        manifest.unlink(missing_ok=True)  # written on success only: a failed or cancelled run never looks done
        key = _layout_key(wf)

        def finish(job: Job) -> None:
            manifest.write_text(json.dumps(dict(key=key, finished=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"))))

        steps = [Step(st.argv, replace=st.output) for st in stages[:-1]] + _steps(stages[-1])
        return _submit(session, "explore", "qc", steps, finish)


_FINGERPRINT_CODE = ("import sys; from cellTools.workflow.fingerprint import file_fingerprint as f; "
                     "h, n = f(sys.argv[1]); print('FINGERPRINT', h, n)")


def fingerprint_job(session: Session) -> Job:
    with session.lock:
        wf = session.workflow
        _check_idle(session)
        path = wf.settings.input
        if not path or not Path(path).is_file():
            raise ApiError(409, f"input {path!r} is missing")

        def finish(job: Job) -> None:
            line = next((x for x in reversed(job.lines) if x.startswith("FINGERPRINT ")), None)
            if line is None:
                raise RuntimeError("fingerprint job printed no result")
            _, sha, size = line.split()
            with session.lock:
                wf.settings.input_sha256, wf.settings.input_bytes = sha, int(size)
                wf.decisions.append(Decision(time=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
                                             phase="input", action="fingerprint", detail=dict(sha256=sha, bytes=int(size))))
                session.autosave()

        return _submit(session, "fingerprint", None, [Step([sys.executable, "-c", _FINGERPRINT_CODE, path])], finish)


def get_job(session: Session, job_id: str) -> Job:
    job = session.runner.get(job_id, session.sid)
    if job is None:
        raise ApiError(404, f"no job {job_id!r}")
    return job


def cancel_job(session: Session, job_id: str) -> dict[str, Any]:
    job = get_job(session, job_id)
    if job.state in ("done", "failed", "cancelled"):
        raise ApiError(409, f"job already {job.state}")
    session.runner.cancel(job)
    return job.info()


# ---- plot data ---------------------------------------------------------------------------------
def _first_file(*cands: Any) -> Path:
    for c in cands:
        if c and Path(c).is_file():
            return Path(c)
    raise data.DataNotFound("table not found; run the phase first")


MARKER_VIEWS = ("groups", "table", "volcano", "dotplot", "engines")


def _markers_view(session: Session, name: str, query: Mapping[str, str]) -> Any:
    """One markers JSON view: groups, table, volcano, dotplot or engines (contract section 6)."""
    if name == "engines":
        return rengine.engines()
    d = phase_decisions(session, "markers")
    groupby = session.workflow.markers.groupby
    if name == "groups":
        return data.markers_groups(store_path(session, "cluster"), query.get("groupby") or groupby,
                                   _metadata(session, session.workflow))
    table = data.markers_table(store_path(session, "markers"))
    if name == "table":
        return data.markers_rows(table, d, query)
    if name == "volcano":
        return data.markers_volcano(table, d, query)
    picks = data.dotplot_picks(table, d, query)
    p_adjust = ((d or {}).get("diagnostics") or {}).get("p_adjust")
    return data.markers_dotplot(store_path(session, "cluster"), groupby, picks, p_adjust,
                                _metadata(session, session.workflow))


def export_markers(session: Session, fmt: str, contrast: str | None) -> tuple[Any, str, str]:
    """(body, filename, media type) of ``GET /api/export/markers``: the file as written, or one contrast of it."""
    if fmt not in ("tsv", "csv"):
        raise ApiError(422, "fmt: must be tsv or csv")
    tsv = store_path(session, "markers")
    path = tsv if fmt == "tsv" else tsv.with_suffix(".csv")
    if not path.is_file():
        raise ApiError(404, "no markers table yet: run markers first")
    try:
        if contrast is not None:
            names = data.contrast_names(data.markers_table(tsv), phase_decisions(session, "markers"))
            if contrast not in names:
                raise data.DataNotFound(f"no contrast '{contrast}'; have: {', '.join(names)}")
        body = data.markers_text(path, "\t" if fmt == "tsv" else ",", contrast)
    except data.DataNotFound as e:
        raise ApiError(404, str(e)) from e
    name = "markers" if contrast is None else f"markers_{re.sub(r'[^A-Za-z0-9]', '_', contrast)}"
    media = "text/tab-separated-values" if fmt == "tsv" else "text/csv"
    return body, f"{name}.{fmt}", f"{media}; charset=utf-8"


def plot_data(session: Session, phase: str, name: str,
              query: Mapping[str, str] | None = None) -> tuple[str, Any]:
    """('json', object) or ('columns', list[Column]) for ``GET /api/data/{phase}/{name}``."""
    _check_phase(session, phase)
    if name != "decisions" and (phase, name) not in session.workflow.profile.views:
        raise ApiError(404, f"no data {phase}/{name} in the {session.workflow.profile.name} workflow")
    try:
        with session.lock:
            out = session.outdir
            if name == "decisions":
                d = phase_decisions(session, phase)
                if d is None:
                    raise data.DataNotFound(f"no decisions.json for {phase!r}: run it first")
                return "json", d
            kind = re.sub(r"^(?:rna|atac)_", "", phase)  # branch phase -> its modality screen: rna_qc -> qc
            if phase == "markers" and name in MARKER_VIEWS:
                return "json", _markers_view(session, name, query or {})
            table = store_path(session, phase).with_suffix(".tsv")  # the QC table sits next to its store
            if (kind, name) == ("qc", "cells"):
                return "columns", data.qc_cells(table)
            if (kind, name) == ("qc", "umap"):
                thr = ((phase_decisions(session, phase) or {}).get("diagnostics") or {}).get("thresholds")
                if thr is None:
                    raise data.DataNotFound("no applied QC thresholds: run qc first")
                return "columns", data.qc_view(out / "explore" / QC_VIEW_STORE, table, thr)
            if (kind, name) == ("qc", "metrics"):
                return "columns", data.atac_qc_cells(table)
            if (kind, name) == ("features", "scree"):
                store = store_path(session, phase)
                diag = (phase_decisions(session, phase) or {}).get("diagnostics") or {}
                return "json", data.scree(_first_file(
                    diag.get("pca_stats_tsv"), f"{store}.pca_stats.tsv", store.with_suffix(".pca_stats.tsv")))
            if kind == "doublets" and name in ("scores", "hist"):
                store = store_path(session, phase)
                diag = (phase_decisions(session, phase) or {}).get("diagnostics") or {}
                stem = str(store).removesuffix(".zarr")
                if name == "scores":
                    return "columns", data.doublet_scores(_first_file(diag.get("scores_tsv"), stem + ".doublet_scores.tsv"))
                return "json", data.doublet_hist(_first_file(diag.get("hist_tsv"), stem + ".doublet_hist.tsv"))
            if (phase, name) == ("cluster", "sweep"):
                return "json", _sweep_rows(session)
            if (kind, name) == ("umap", "embedding"):
                branch = phase[: len(phase) - len(kind)]  # "rna_" for rna_umap, "" for the WNN umap
                return "columns", data.embedding(store_path(session, phase), store_path(session, branch + "cluster"))
    except (data.BadQuery, data.MetadataError) as e:
        raise ApiError(422, str(e)) from e
    except data.DataNotFound as e:
        raise ApiError(404, str(e)) from e
    raise ApiError(404, f"no data {phase}/{name}")


def _sweep_rows(session: Session) -> list[dict]:
    """The criterion table of the last explore sweep, else of the last (auto) cluster run."""
    explore = data.read_decisions(session.outdir / EXPLORE_STORE, session.workflow.profile.tools["cluster"])
    for d in (explore, phase_decisions(session, "cluster")):
        rows = ((d or {}).get("diagnostics") or {}).get("criterion")
        if rows:  # the grid is built by repeated addition: 0.6000000000000001 -> 0.6
            return [{**r, "resolution": round(r["resolution"], 3)} if "resolution" in r else r for r in rows]
    raise data.DataNotFound("no resolution sweep yet: run the exploration (or an auto resolution)")

