"""A stdlib stand-in of ``cellTools.workflow.Workflow``: same document, same lock rules."""
from __future__ import annotations

import copy
import datetime as dt
import hashlib
import json

from .data import load_schema

SCHEMA = load_schema()
PHASES = SCHEMA["phases"]
SCHEMA_JSON = SCHEMA["schema"]
DEPS = {"qc": (), "features": ("qc",), "doublets": ("features",), "graph": ("doublets",),
        "umap": ("graph",), "cluster": ("graph",), "markers": ("cluster",)}
MODELS = {"qc": "QC", "features": "Features", "doublets": "Doublets", "graph": "Graph",
          "umap": "Umap", "cluster": "Cluster", "markers": "Markers"}


class Conflict(ValueError):
    """Maps to HTTP 409."""


class Invalid(ValueError):
    """Maps to HTTP 422."""


def now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


# Fields a newer schema adds; the checked-in fixture predates them until it is regenerated.
FALLBACK_PROPS = {"markers": {"metadata": {"anyOf": [{"type": "string"}, {"type": "null"}]}}}


def field_props(phase: str) -> dict:
    return {**FALLBACK_PROPS.get(phase, {}), **SCHEMA_JSON["$defs"][MODELS[phase]]["properties"]}


def _check_type(name: str, spec: dict, v) -> None:
    variants = spec.get("anyOf") or [spec]
    for s in variants:
        t = s.get("type")
        if "const" in s and v == s["const"]:
            return
        if "enum" in s and v in s["enum"]:
            return
        if t == "null" and v is None:
            return
        if t == "boolean" and isinstance(v, bool):
            return
        if t == "integer" and isinstance(v, int) and not isinstance(v, bool):
            return
        if t == "number" and isinstance(v, (int, float)) and not isinstance(v, bool):
            return
        if t == "string" and isinstance(v, str) and "enum" not in s and "const" not in s:
            return
        if t == "array" and isinstance(v, list):   # contrasts: checked by markers.check_contrasts
            return
    raise Invalid("%s: %r is not a valid value" % (name, v))


class MockWorkflow:
    def __init__(self, input_path: str, outdir: str):
        defaults = copy.deepcopy(SCHEMA["defaults"])
        self.doc = defaults
        self.doc["markers"].setdefault("metadata", None)  # the stage-3 fixture predates the field (see FALLBACK_PROPS)
        self.doc["settings"]["input"] = input_path
        self.doc["settings"]["outdir"] = outdir
        self.doc["settings"]["threads"] = 4
        self.doc["tool_versions"] = {}
        self.cached: set = set()   # (phase, params_hash) of results the real server would hold in its cache

    # -- views ---------------------------------------------------------------------------
    def active(self, phase: str) -> bool:
        return phase != "doublets" or bool(self.doc["doublets"]["enabled"])

    def upstream(self, phase: str) -> list:
        out, todo = [], list(DEPS[phase])
        while todo:
            p = todo.pop(0)
            if self.active(p):
                out.append(p)
            else:
                todo = list(DEPS[p]) + todo
        return out

    def ancestors(self, phase: str) -> list:
        seen, todo = set(), self.upstream(phase)
        while todo:
            p = todo.pop()
            if p not in seen:
                seen.add(p)
                todo += self.upstream(p)
        return [p for p in PHASES if p in seen]

    def tool_params(self, phase: str) -> dict:
        out = {}
        for owner in PHASES:
            for name, spec in field_props(owner).items():
                if (spec.get("tool_phase") or owner) == phase:
                    out[owner + "." + name] = self.doc[owner][name]
        return out

    def params_hash(self, phase: str) -> str:
        st = self.doc["settings"]
        payload = {"phase": phase, "input": st["input_sha256"] or st["input"], "seed": st["seed"],
                   "params": self.tool_params(phase),
                   "upstream": [self.params_hash(p) for p in self.upstream(phase)]}
        return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()[:16]

    def is_current(self, phase: str) -> bool:
        run = self.doc["runs"].get(phase)
        return run is not None and run["params_hash"] == self.params_hash(phase)

    def cache_hit(self, phase: str) -> bool:
        return (phase, self.params_hash(phase)) in self.cached and all(self.is_current(u) for u in self.upstream(phase))

    def cache_view(self) -> dict:
        hit = {p: self.active(p) and self.cache_hit(p) for p in PHASES}
        return dict(enabled=True, limit_bytes=10 * 10**9, entries=len(self.cached), bytes=len(self.cached) * 40 * 10**6,
                    in_use_bytes=len(self.doc["runs"]) * 40 * 10**6, hit=dict(hit, explore=False))

    def view(self, tool_decisions=None, running_job=None, qc_view=None) -> dict:
        """The shape of ``GET /api/workflow`` of the real server."""
        d = copy.deepcopy(self.doc)
        tool_decisions = tool_decisions or {}
        warnings = {p: [str(w) for w in tool_decisions[p].get("warnings", [])] for p in self.doc["runs"]
                    if p in tool_decisions and tool_decisions[p].get("warnings")}
        for p in self.doc["runs"]:
            if p not in tool_decisions and p != "umap":   # umap has no decisions.json by design
                warnings[p] = ["%s wrote no decisions.json: resolved values unknown" % p]
        return dict(
            parameters={p: d[p] for p in PHASES}, settings=d["settings"], explore=d["explore"],
            status=d["status"], runs=d["runs"], decisions=d["decisions"],
            is_current={p: self.is_current(p) for p in PHASES}, active={p: self.active(p) for p in PHASES},
            input_ok=True, tool_decisions=tool_decisions, warnings=warnings,
            tool_versions=d["tool_versions"], running_job=running_job, cache=self.cache_view(), qc_view=qc_view)

    # -- actions -------------------------------------------------------------------------
    def log(self, phase: str, action: str, **detail) -> None:
        self.doc["decisions"].append(dict(time=now(), phase=phase, action=action, detail=detail))

    def check(self, phase: str) -> None:
        if phase not in PHASES and phase != "explore":
            raise Invalid("unknown phase %r; phases are %s" % (phase, ", ".join(PHASES)))

    def set(self, phase: str, values: dict) -> None:
        self.check(phase)
        if phase == "explore":   # the sweep settings: not a phase, never locked, not logged
            props = SCHEMA_JSON["$defs"]["ClusterExplore"]["properties"]
            for k, v in values.items():
                if k not in props:
                    raise Invalid("%s: unknown field" % k)
                _check_type(k, props[k], v)
            self.doc["explore"]["cluster"].update(values)
            return
        if self.doc["status"][phase] == "locked":
            raise Conflict("phase %r is locked; reopen it first" % phase)
        props = field_props(phase)
        for k, v in values.items():
            if k not in props:
                raise Invalid("%s.%s: unknown field" % (phase, k))
            _check_type("%s.%s" % (phase, k), props[k], v)
        self.doc[phase].update(values)
        self.log(phase, "set", **values)

    def mark_run(self, phase: str, output: str, resolved: dict) -> None:
        if self.doc["status"][phase] == "locked":
            raise Conflict("phase %r is locked; reopen it first" % phase)
        self.doc["runs"][phase] = dict(params_hash=self.params_hash(phase), output=output,
                                       finished=now(), resolved=resolved)
        self.cached.add((phase, self.doc["runs"][phase]["params_hash"]))
        self.log(phase, "run", output=output, resolved=resolved)

    def lock(self, phase: str) -> None:
        self.check(phase)
        if not self.active(phase):
            raise Conflict("phase %r is switched off" % phase)
        for earlier in self.ancestors(phase):
            if self.doc["status"][earlier] != "locked":
                raise Conflict("lock %r before %r" % (earlier, phase))
        if not self.is_current(phase):
            raise Conflict("run %r with its current parameters before locking it" % phase)
        self.doc["status"][phase] = "locked"
        self.log(phase, "lock")

    def reopen(self, phase: str) -> list:
        self.check(phase)
        self.doc["status"][phase] = "open"
        stale = [p for p in PHASES if phase in self.ancestors(p) and self.doc["status"][p] == "locked"]
        for p in stale:
            self.doc["status"][p] = "stale"
        self.log(phase, "reopen", made_stale=stale)
        return stale

    def load(self, data: dict, input_path=None, outdir=None) -> None:
        if data.get("format") != self.doc["format"]:
            raise Invalid("format %s is not supported (want %s)" % (data.get("format"), self.doc["format"]))
        threads = self.doc["settings"].get("threads", 4)
        doc = copy.deepcopy(data)
        doc["settings"].setdefault("threads", threads)
        if input_path is not None:
            doc["settings"]["input"] = input_path
        if outdir is not None:
            doc["settings"]["outdir"] = outdir
        self.doc = doc

    # -- files ---------------------------------------------------------------------------
    def shared(self) -> dict:
        d = copy.deepcopy(self.doc)
        d["settings"].pop("threads", None)
        return d


def to_yaml(obj, indent: int = 0) -> str:
    """Minimal YAML writer for JSON-like data (the real server uses PyYAML)."""
    pad = "  " * indent
    scalar = lambda v: json.dumps(v) if isinstance(v, str) else ("null" if v is None else json.dumps(v))
    lines = []
    if isinstance(obj, dict):
        if not obj:
            return pad + "{}\n"
        for k, v in obj.items():
            if isinstance(v, (dict, list)) and v:
                lines.append("%s%s:\n%s" % (pad, k, to_yaml(v, indent + 1)))
            else:
                lines.append("%s%s: %s\n" % (pad, k, "{}" if v == {} else "[]" if v == [] else scalar(v)))
    else:
        for v in obj:
            if isinstance(v, (dict, list)) and v:
                body = to_yaml(v, indent + 1).lstrip()
                lines.append("%s- %s" % (pad, body))
            else:
                lines.append("%s- %s\n" % (pad, scalar(v)))
    return "".join(lines)
