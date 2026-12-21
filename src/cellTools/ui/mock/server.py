"""Mock of the cellStudio API (contract sections 3 and 4), stdlib only.

It keeps a workflow document with the real lock/stale semantics, runs fake jobs that stream log
lines over SSE, and serves plot data from fixtures. No tool is run.
"""
from __future__ import annotations

import gzip
import hashlib
import importlib.util
import json
import math
import mimetypes
import re
import statistics
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, unquote, urlparse

from . import data, markers
from .state import PHASES, Conflict, Invalid, MockWorkflow, now, to_yaml

STATIC = Path(__file__).resolve().parent.parent / "static"
COLUMNS_MIME = "application/x-cellstudio-columns"
MAX_WORKFLOW_BYTES = 256 * 1024   # as the real server


def _load_docs():
    """server/docs.py by path: it is stdlib only, but importing cellTools.ui.server needs fastapi."""
    spec = importlib.util.spec_from_file_location("cellstudio_docs", STATIC.parent / "server" / "docs.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


docs = _load_docs()


class Job:
    def __init__(self, jid: str, phase: str, kind: str):
        self.id, self.phase, self.kind = jid, phase, kind
        self.state, self.exit = "queued", None
        self.started, self.finished = None, None
        # as the real queue: queued, first in line, then running (mock jobs never wait behind others)
        self.events: list = [{"type": "state", "state": "queued"}, {"type": "position", "position": 1}]
        self.cv = threading.Condition()
        self.cancel = threading.Event()

    def emit(self, ev: dict) -> None:
        with self.cv:
            self.events.append(ev)
            self.cv.notify_all()

    def set_state(self, state: str) -> None:
        self.state = state
        if state == "running":
            self.started = now()
        if state in ("done", "failed", "cancelled"):
            self.finished = now()
        self.emit({"type": "state", "state": state})

    def view(self) -> dict:
        return dict(id=self.id, kind=self.kind, state=self.state, exit=self.exit, phase=self.phase,
                    started=self.started, finished=self.finished,
                    position=1 if self.state == "queued" else 0)


class App:
    def __init__(self, input_path: str, outdir: str, preset: str = "fresh", n_cells: int = 0,
                 speed: float = 1.0):
        self.wf = MockWorkflow(input_path, outdir)
        self.lock = threading.RLock()
        cells = data.load_cells()
        self.cells = data.scale_cells(cells, n_cells) if n_cells else cells
        self.n = len(self.cells["total_counts"])
        self.speed = speed
        self.jobs: dict[str, Job] = {}
        self.current: Job | None = None
        self.qc_pass: list | None = None
        self.qc_view: str | None = None  # when the all-cells layout of the QC screen was "computed"
        self.decisions: dict[str, dict] = {}
        self.markers: markers.Run | None = None
        self.scree = data.make_scree()
        self.sweep = data.make_sweep()   # rows of an auto cluster run
        self.umap = data.make_umap(self.cells)
        self.hist = data.make_doublet_hist()
        self.scores = data.make_doublet_scores(self.n, self.hist["threshold"])
        if preset in ("qc", "all"):
            self._fingerprint()
            self._finish("qc")
        if preset == "all":
            for p in ("features", "graph", "umap", "cluster"):
                self._finish(p)
            for p in ("qc", "features"):
                self.wf.lock(p)

    # -- fake tools ----------------------------------------------------------------------
    def _fingerprint(self) -> None:
        st = self.wf.doc["settings"]
        p = Path(st["input"])
        if p.is_file():
            h = hashlib.sha256()
            with open(p, "rb") as f:
                for blk in iter(lambda: f.read(1 << 20), b""):
                    h.update(blk)
            st["input_sha256"], st["input_bytes"] = h.hexdigest(), p.stat().st_size
        else:
            st["input_sha256"] = hashlib.sha256(b"mock:" + st["input"].encode()).hexdigest()
            st["input_bytes"] = 211_934_722
        self.wf.log("input", "fingerprint", sha256=st["input_sha256"], bytes=st["input_bytes"])

    def _qc(self, qc: dict) -> dict:
        c = self.cells
        resolved, rules, thr = {}, {}, {}
        mad_rule = "MAD %s bound (3 x 1.4826 x MAD) on log1p %s"

        def mad_bound(col: str, upper: bool) -> float:
            xs = [math.log1p(v) for v in c[col]]
            med = statistics.median(xs)
            mad = statistics.median(abs(x - med) for x in xs)
            return math.expm1(med + (1 if upper else -1) * 3 * 1.4826 * mad)

        for name, col, upper in (("min_genes", "n_genes", False), ("max_genes", "n_genes", True),
                                 ("min_counts", "total_counts", False), ("max_counts", "total_counts", True)):
            v = qc[name]
            if v == "auto":
                v = round(mad_bound(col, upper), 1)
                resolved[name] = v
                rules[name] = mad_rule % ("upper" if upper else "lower", col)
            thr[name] = v
        for name in ("min_complexity", "min_pct_mt", "max_pct_mt"):
            thr[name] = qc[name]
        fails = {k: 0 for k, v in thr.items() if v is not None}
        passed = []
        for i in range(self.n):
            ng, tc, pm, cx = (c["n_genes"][i], c["total_counts"][i], c["pct_mt"][i], c["complexity"][i])
            bad = [k for k, ok in (
                ("min_genes", thr["min_genes"] is None or ng >= thr["min_genes"]),
                ("max_genes", thr["max_genes"] is None or ng <= thr["max_genes"]),
                ("min_counts", thr["min_counts"] is None or tc >= thr["min_counts"]),
                ("max_counts", thr["max_counts"] is None or tc <= thr["max_counts"]),
                ("min_complexity", thr["min_complexity"] is None or cx >= thr["min_complexity"]),
                ("min_pct_mt", thr["min_pct_mt"] is None or pm >= thr["min_pct_mt"]),
                ("max_pct_mt", thr["max_pct_mt"] is None or pm < thr["max_pct_mt"])) if not ok]
            for k in bad:
                fails[k] += 1
            passed.append(0 if bad else 1)
        self.qc_pass = passed
        warnings = []
        if qc["mt_prefix"] != "MT-":  # the sample is human
            warnings.append("no gene matches --mt-prefix %r" % qc["mt_prefix"])
        return dict(schema=1, tool="cellQC-rna", version="0.0.0", phase="qc", resolved=resolved,
                    rules=rules, warnings=warnings,
                    counts=dict(cells_in=self.n, cells_pass=sum(passed), failed_by=fails),
                    diagnostics=dict(thresholds=thr, mt_genes=13))

    def _decisions(self, phase: str) -> dict:
        doc = self.wf.doc
        base = dict(schema=1, version="0.0.0", phase=phase, resolved={}, rules={}, warnings=[], diagnostics={})
        if phase == "qc":
            return self._qc(doc["qc"])
        if phase == "features":
            s = self.scree
            sel = doc["features"]["select_pcs"]
            want = {"elbow": ("elbow",), "asymptote": ("asymptote",), "jackstraw": ("jackstraw",),
                    "both": ("elbow", "jackstraw"), "none": ()}[sel]
            return {**base, "tool": "cellRNA", "version": "0.0.0",
                    "counts": dict(cells_in=self.n, cells_kept=self.n_pass(), genes_in=32286,
                                   genes_kept=20300, hvg=doc["features"]["n_hvg"]),
                    "diagnostics": dict(n_pcs=doc["features"]["n_pcs"], select_pcs=sel,
                                        n_pcs_elbow=s["n_pcs_elbow"] if "elbow" in want else None,
                                        n_pcs_asymptote=s["n_pcs_asymptote"] if "asymptote" in want else None,
                                        n_pcs_jackstraw=s["n_pcs_jackstraw"] if "jackstraw" in want else None,
                                        pca_stats_tsv="02_features.zarr.pca_stats.tsv",
                                        seed=doc["settings"]["seed"])}
        if phase == "doublets":
            d = doc["doublets"]
            res, rules = {}, {}
            for k, v, rule in (("threshold", self.hist["threshold"], "valley between the two score modes"),
                               ("sim_ratio", 2.0, "split-half reliability 0.95, clamped to 1-4"),
                               ("n_neighbors", 42, "grid around 0.5 sqrt(n), leave-one-out log-loss")):
                if d[k] == "auto":
                    res[k], rules[k] = v, rule
            flagged = sum(1 for s in self.scores if s >= self.hist["threshold"])
            return {**base, "tool": "cellDoublet-rna", "resolved": res, "rules": rules,
                    "counts": dict(cells_in=self.n, flagged=flagged),
                    "warnings": ["no valley in the score histogram: using the expected-rate threshold (flags the top %.0f%%)" % (100 * d["expected_doublet_rate"])],
                    "diagnostics": dict(threshold_rule="expected-rate fallback", expected_rate=d["expected_doublet_rate"],
                                        threshold=self.hist["threshold"], n_neighbors=42, n_neighbors_adjusted=42, n_pcs=20,
                                        n_simulated=2 * self.n_pass(), doublets_store="03_doublets.zarr",
                                        scores_tsv="03_doublets.zarr.doublet_scores.tsv",
                                        hist_tsv="03_doublets.zarr.doublet_hist.tsv",
                                        pca_stats_tsv="03_doublets.zarr.pca_stats.tsv",
                                        seed=doc["settings"]["seed"])}
        if phase == "graph":
            g = doc["graph"]
            res, rules = {}, {}
            k = max(5, round(0.5 * math.sqrt(self.n)))
            if g["n_neighbors"] == "auto":
                res["n_neighbors"], rules["n_neighbors"] = k, "round(0.5 sqrt(n_cells)), at least 5"
            up = doc["features"]["use_pcs"]
            if isinstance(up, str):
                key = "n_pcs_" + up.split("-")[1]
                res["use_pcs"] = self.scree[key]
                rules["use_pcs"] = "--n-dims %s: count stored by select_pcs" % up
            return {**base, "tool": "cellNeighbors", "resolved": res, "rules": rules,
                    "counts": dict(cells=self.n_pass(), cells_without_embedding=0),
                    "diagnostics": dict(k=res.get("n_neighbors", g["n_neighbors"]),
                                        n_dims=res.get("use_pcs", up or 50), method=g["method"],
                                        weights=g["weights"], use_rep="X_pca")}
        if phase == "cluster":
            c = doc["cluster"]
            res, rules = {}, {}
            if c["resolution"] == "auto":
                res["resolution"], rules["resolution"] = 0.6, "finest resolution with mean pairwise ARI >= 0.9"
            return {**base, "tool": "cellCluster", "resolved": res, "rules": rules,
                    "counts": dict(cells=self.n_pass(), clusters=9),
                    "diagnostics": dict(modularity=0.74, resolution=res.get("resolution", c["resolution"]),
                                        mode="flat", seed=doc["settings"]["seed"],
                                        **(dict(criterion=self.sweep) if res else {}))}
        return None  # umap writes no decisions.json

    def n_pass(self) -> int:
        return sum(self.qc_pass) if self.qc_pass else self.n

    def _finish(self, phase: str) -> None:
        if phase == "markers":
            self.markers = markers.Run(self.wf.doc["markers"])
            dec = self.markers.decisions()
            dec["diagnostics"]["seed"] = self.wf.doc["settings"]["seed"]
        else:
            dec = self._decisions(phase)
        if dec is not None:
            self.decisions[phase] = dec
        self.wf.mark_run(phase, "%s/%s.zarr" % (self.wf.doc["settings"]["outdir"], phase),
                         dec["resolved"] if dec else {})

    def state(self) -> dict:
        """The body of GET /api/workflow (and of every endpoint that returns the state)."""
        running = self.current.id if self.current and self.current.state in ("queued", "running") else None
        td = {p: d for p, d in self.decisions.items() if p in self.wf.doc["runs"]}
        return self.wf.view(td, running, qc_view=self.qc_view and dict(finished=self.qc_view, current=True))

    # -- jobs ----------------------------------------------------------------------------
    def start_job(self, phase: str, kind: str) -> Job:
        with self.lock:
            if self.current and self.current.state in ("queued", "running"):
                raise Conflict("a job is running; wait for it or cancel it")
            if kind == "run":
                self.wf.check(phase)
                if not self.wf.active(phase):
                    raise Conflict("phase %r is switched off" % phase)
                if self.wf.doc["status"][phase] == "locked":
                    raise Conflict("phase %r is locked; reopen it first" % phase)
                for up in self.wf.upstream(phase):
                    if up not in self.wf.doc["runs"]:
                        raise Conflict("run %r before %r" % (up, phase))
            job = Job("j%d" % (len(self.jobs) + 1), None if kind == "fingerprint" else phase, kind)
            self.jobs[job.id] = job
            self.current = job
        threading.Thread(target=self._work, args=(job,), daemon=True).start()
        return job

    def explore_rows(self) -> list:
        ex = self.wf.doc["explore"]["cluster"]
        return data.make_sweep(ex["resolution_min"], ex["resolution_max"], ex["resolution_step"], ex["seeds"], auto=False)

    def _lines(self, job: Job) -> list:
        wf = self.wf.doc
        ex = wf["explore"]["cluster"]
        if job.kind == "fingerprint":
            return ["sha256 of %s" % wf["settings"]["input"], "read 64 MiB", "read 128 MiB", "read 192 MiB",
                    "done"]
        if job.kind == "explore" and job.phase == "qc":
            return ["cellQC-rna --min-genes 0 --max-pct-mt 101  (every gate off)", "cellRNA --n-pcs 30",
                    "umap-learn layout of all cells"]
        if job.kind == "explore":
            return ["cellCluster --mode sweep --resolution-min %s --resolution-max %s --resolution-step %s --sweep-seeds %s"
                    % (ex["resolution_min"], ex["resolution_max"], ex["resolution_step"], ex["seeds"])] + [
                "resolution %.3g: %d clusters, mean ARI %s" % (r["resolution"], r["clusters"],
                                                                r["mean_pairwise_ari"]) for r in self.explore_rows()]
        if job.kind == "run" and self.wf.cache_hit(job.phase):
            return ["cache hit: %s" % self.wf.params_hash(job.phase)]
        tool = dict(qc="cellQC-rna", features="cellRNA", doublets="cellDoublet-rna", graph="cellNeighbors",
                    umap="umap-learn", cluster="cellCluster", markers="cellMarkers")[job.phase]
        return ["$ %s --input %s --seed %s" % (tool, wf["settings"]["input"], wf["settings"]["seed"]),
                "reading %d cells" % self.n] + ["step %d/12 ..." % i for i in range(1, 13)] + [
                "writing store", "%s: done" % tool]

    def _work(self, job: Job) -> None:
        job.set_state("running")
        try:
            for line in self._lines(job):
                if job.cancel.wait(0.18 / self.speed):
                    job.emit(dict(type="log", line="cancelled"))
                    job.exit = -15
                    job.set_state("cancelled")
                    return
                job.emit(dict(type="log", line=line))
            with self.lock:
                if job.kind == "fingerprint":
                    self._fingerprint()
                elif job.kind == "run":
                    self._finish(job.phase)
                elif job.kind == "explore" and job.phase == "qc":
                    self.qc_view = now()
                elif job.kind == "explore":
                    self.decisions["cluster.explore"] = dict(diagnostics=dict(criterion=self.explore_rows()))
            job.exit = 0
            job.set_state("done")
        except Exception as e:  # noqa: BLE001 - a failed fake run
            job.emit(dict(type="log", line="error: %s" % e))
            job.exit = 1
            job.set_state("failed")

    # -- plot data -----------------------------------------------------------------------
    def plot_data(self, phase: str, name: str):
        """(content type, bytes) or raise KeyError for 404."""
        runs = self.wf.doc["runs"]
        if name == "decisions":
            if phase not in self.decisions:
                raise KeyError("no run of %r yet" % phase)
            return "application/json", json.dumps(self.decisions[phase]).encode()
        if (phase, name) == ("qc", "cells"):
            if "qc" not in runs:
                raise KeyError("run qc first: the per-cell metrics come from its run")
            c = self.cells
            cols = [(k, "float32", c[k]) for k in data.QC_COLUMNS] + [("pass_qc", "uint8", self.qc_pass)]
            return COLUMNS_MIME, data.encode_columns(self.n, cols)
        if (phase, name) == ("qc", "umap"):
            if not self.qc_view:
                raise KeyError("no layout of all cells yet")
            u, c = self.umap, self.cells
            codes = data.removed_by(c, self.decisions["qc"]["diagnostics"]["thresholds"])
            return COLUMNS_MIME, data.encode_columns(self.n, [
                ("x", "float32", u["x"]), ("y", "float32", u["y"]), ("removed_by", "uint8", codes, list(data.REMOVED_BY)),
                *((m, "float32", c[m]) for m in ("total_counts", "n_genes", "pct_mt", "complexity"))])
        need = dict(features="features", doublets="doublets", cluster="cluster", umap="umap")
        if (phase, name) == ("cluster", "sweep"):
            rows = ((self.decisions.get("cluster.explore") or self.decisions.get("cluster") or {})
                    .get("diagnostics", {}).get("criterion"))
            if not rows:
                raise KeyError("no resolution sweep yet: run the exploration (or an auto resolution)")
            return "application/json", json.dumps(rows).encode()
        if phase not in need or need[phase] not in runs:
            raise KeyError("run %r first" % phase)
        if (phase, name) == ("features", "scree"):
            return "application/json", json.dumps(self.scree["rows"]).encode()
        if (phase, name) == ("doublets", "hist"):
            return "application/json", json.dumps(self.hist).encode()
        if (phase, name) == ("doublets", "scores"):
            t = self.hist["threshold"]
            return COLUMNS_MIME, data.encode_columns(self.n, [
                ("score", "float32", self.scores), ("predicted", "uint8", [int(s >= t) for s in self.scores])])
        if (phase, name) == ("umap", "embedding"):
            u, c = self.umap, self.cells
            keep = [i for i in range(self.n) if not self.qc_pass or self.qc_pass[i]]   # QC-passed cells only
            pick = lambda a: [a[i] for i in keep]  # noqa: E731
            cols = [("x", "float32", pick(u["x"])), ("y", "float32", pick(u["y"]))]
            if "cluster" in runs:
                cols.append(("cluster", "uint16", pick(u["cluster"]), u["categories"]))
            cols += [("total_counts", "float32", pick(c["total_counts"])), ("n_genes", "float32", pick(c["n_genes"])),
                     ("pct_mt", "float32", pick(c["pct_mt"])), ("pass_qc", "uint8", [1] * len(keep))]
            return COLUMNS_MIME, data.encode_columns(len(keep), cols)
        raise KeyError("no such data %s/%s" % (phase, name))

    def export_script(self) -> str:
        d = self.wf.doc
        st, qc = d["settings"], d["qc"]
        gates = "".join(" %s %s" % (f, qc[k]) for k, f in (("min_genes", "--min-genes"), ("max_pct_mt", "--max-pct-mt"))
                        if qc[k] is not None)
        return ("#!/bin/sh\n# mock export: the real one comes from cellTools.workflow.build\nset -eu\n"
                "cellQC-rna -i %s -o %s/01_qc.zarr --mt-prefix %s%s\n" % (st["input"], st["outdir"], qc["mt_prefix"], gates))


def make_handler(app: App):
    class H(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, fmt, *args):  # quiet
            pass

        # -- helpers
        def send(self, code: int, body: bytes, ctype: str, extra: dict | None = None, gz: bool = False):
            if gz and len(body) > 512 and "gzip" in self.headers.get("Accept-Encoding", ""):
                body = gzip.compress(body, 3)
                extra = {**(extra or {}), "Content-Encoding": "gzip"}
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            for k, v in (extra or {}).items():
                self.send_header(k, v)
            self.end_headers()
            self.wfile.write(body)

        def json(self, obj, code: int = 200):
            self.send(code, json.dumps(obj).encode(), "application/json", gz=True)

        def err(self, code: int, msg):
            self.json({"detail": msg}, code)

        def body(self) -> dict:
            n = int(self.headers.get("Content-Length") or 0)
            return json.loads(self.rfile.read(n) or b"{}") if n else {}

        # -- routing
        def do_GET(self):
            self.route("GET")

        def do_POST(self):
            self.route("POST")

        def do_PUT(self):
            self.route("PUT")

        def route(self, method: str):
            url = urlparse(self.path)
            path, q = url.path, parse_qs(url.query)
            try:
                if path.startswith("/api/"):
                    self.api(method, path[5:], q)
                elif method == "GET" and path.startswith("/docs/"):
                    self.doc(path[6:])
                elif method == "GET":
                    self.static(path)
                else:
                    self.err(405, "method not allowed")
            except Conflict as e:
                self.err(409, str(e))
            except Invalid as e:
                self.err(422, str(e))
            except KeyError as e:
                self.err(404, e.args[0] if e.args else "not found")
            except (BrokenPipeError, ConnectionResetError):
                pass
            except Exception as e:  # noqa: BLE001
                self.err(500, "%s: %s" % (type(e).__name__, e))

        def doc(self, rel: str):
            found = docs.read(unquote(rel))
            if found is None:
                return self.err(404, "%s: no such document" % rel)
            self.send(200, found[0], found[1])

        def static(self, path: str):
            rel = "index.html" if path in ("/", "") else path.lstrip("/")
            f = (STATIC / rel).resolve()
            if STATIC.resolve() not in f.parents or not f.is_file():
                return self.err(404, "not found")
            ctype = mimetypes.guess_type(str(f))[0] or "application/octet-stream"
            if f.suffix in (".js", ".mjs"):
                ctype = "text/javascript"
            self.send(200, f.read_bytes(), ctype + ("; charset=utf-8" if ctype.startswith("text/") else ""))

        def api(self, method: str, p: str, q: dict):
            wf = app.wf
            with app.lock:
                if (method, p) == ("GET", "schema"):
                    s = data.load_schema()
                    s.pop("defaults")
                    return self.json(s)
                if (method, p) == ("GET", "session"):  # the mock always runs one RNA session
                    from cellTools.workflow import get_profile, modality_names
                    profiles = [get_profile(n) for n in modality_names()]
                    return self.json(dict(
                        modality="rna", outdir=None, shared=False, build="mock",
                        modalities=[dict(name=pr.name, label=pr.label, summary=pr.summary,
                                         input_label=pr.input_label, input_suffixes=list(pr.input_suffixes))
                                    for pr in profiles]))
                if (method, p) == ("GET", "workflow"):
                    return self.json(app.state())
                if (method, p) == ("PUT", "workflow/params"):
                    b = self.body()
                    if b.get("phase") == "markers":
                        markers.check_params(b.get("values") or {}, wf.doc["markers"])
                        if "contrasts" in b["values"]:
                            b["values"]["contrasts"] = markers.normalise(b["values"]["contrasts"])
                    wf.set(b.get("phase", ""), b.get("values") or {})
                    return self.json(app.state())
                if (method, p) == ("POST", "workflow/load"):
                    b = self.body()
                    has_path, has_content = b.get("path") is not None, b.get("content") is not None
                    if has_path == has_content:
                        raise Invalid("give either path or content")
                    if has_content:
                        if len(b["content"].encode()) > MAX_WORKFLOW_BYTES:
                            return self.err(413, "workflow file larger than %d KiB" % (MAX_WORKFLOW_BYTES // 1024))
                        if b.get("format") not in ("yaml", "json"):
                            raise Invalid("format must be yaml or json")
                    name = "uploaded file" if has_content else b["path"]
                    try:
                        text = b["content"] if has_content else Path(b["path"]).read_text()
                    except OSError as e:
                        raise Invalid("cannot read %s: %s" % (name, e))
                    try:
                        doc = json.loads(text)
                    except ValueError:
                        raise Invalid("%s: the mock reads JSON files only (the real server reads yaml too)" % name)
                    if not isinstance(doc, dict):
                        raise Invalid("%s: not a workflow file" % name)
                    wf.load(doc, b.get("input"), b.get("outdir"))
                    return self.json(app.state())
                if (method, p) == ("GET", "workflow/save"):
                    fmt = (q.get("fmt") or ["yaml"])[0]
                    doc = wf.shared()
                    if fmt == "json":
                        return self.send(200, (json.dumps(doc, indent=2) + "\n").encode(), "application/json",
                                         {"Content-Disposition": 'attachment; filename="workflow.json"'})
                    return self.send(200, to_yaml(doc).encode(), "application/x-yaml",
                                     {"Content-Disposition": 'attachment; filename="workflow.yaml"'})
                if (method, p) == ("POST", "cache/clear"):
                    if app.current and app.current.state == "running":
                        raise Conflict("a job is running")
                    wf.cached.clear()
                    return self.json(app.state())
                if (method, p) == ("POST", "input/fingerprint"):
                    return self.json(app.start_job("input", "fingerprint").view())
                m = re.fullmatch(r"phases/(\w+)/(run|lock|reopen|explore)", p)
                if method == "POST" and m:
                    phase, act = m.groups()
                    if act == "run" and phase == "markers":
                        markers.check_groups(wf.doc["markers"])
                    if act == "run":
                        return self.json(app.start_job(phase, "run").view())
                    if act == "explore":
                        if phase not in ("cluster", "qc"):
                            raise Invalid("only cluster and qc have an explore")
                        if phase == "qc" and "qc" not in app.wf.doc["runs"]:
                            raise Conflict("run 'qc' first: the view colours the cells by its gates")
                        return self.json(app.start_job(phase, "explore").view())
                    job = app.current
                    if job and job.state in ("queued", "running"):   # as the real backend: only a job that uses the phase blocks it
                        wf.check(phase)
                        used = [job.phase] + (wf.ancestors(job.phase) if act == "reopen" and job.phase in PHASES else [])
                        if job.phase not in PHASES or phase in used:
                            raise Conflict("a %s job is running and uses phase %r; wait for it or cancel it" % (job.phase, phase))
                    wf.lock(phase) if act == "lock" else wf.reopen(phase)
                    return self.json(app.state())
                m = re.fullmatch(r"jobs/(\w+)(?:/(events|cancel))?", p)
                if m:
                    job = app.jobs.get(m.group(1))
                    if job is None:
                        raise KeyError("no job %s" % m.group(1))
                    if m.group(2) == "cancel" and method == "POST":
                        job.cancel.set()
                        return self.json(job.view())
                    if m.group(2) is None and method == "GET":
                        return self.json(job.view())
                    if m.group(2) == "events" and method == "GET":
                        pass  # streamed below, outside the lock
                    else:
                        raise KeyError("not found")
                else:
                    job = None
                mk = markers.Api(app.markers)
                if method == "GET" and p == "data/markers/groups":
                    return self.json(mk.groups("cluster" in wf.doc["runs"], (q.get("groupby") or [None])[0] or wf.doc["markers"]["groupby"],
                                               wf.doc["markers"].get("metadata")))
                if method == "GET" and p == "data/markers/table":
                    return self.json(mk.table(q))
                if method == "GET" and p == "data/markers/volcano":
                    return self.json(mk.volcano(q))
                if method == "GET" and p == "data/markers/dotplot":
                    return self.json(mk.dotplot(q))
                if method == "GET" and p == "data/markers/engines":
                    return self.json(markers.engines())
                if method == "GET" and p == "export/markers":
                    fmt = (q.get("fmt") or [""])[0]
                    body, name = mk.export(fmt, q)
                    ctype = "text/tab-separated-values" if fmt == "tsv" else "text/csv"
                    return self.send(200, body, ctype + "; charset=utf-8",
                                     {"Content-Disposition": 'attachment; filename="%s"' % name})
                m2 = re.fullmatch(r"data/(\w+)/(\w+)", p)
                if method == "GET" and m2:
                    ctype, body = app.plot_data(*m2.groups())
                    return self.send(200, body, ctype, gz=True)
                if (method, p) == ("GET", "export/script"):
                    return self.send(200, app.export_script().encode(), "text/x-shellscript")
                m3 = re.fullmatch(r"phases/(\w+)/log", p)
                if method == "GET" and m3:
                    last = [j for j in app.jobs.values() if j.phase == m3.group(1)]
                    if not last:
                        raise KeyError("no log yet for %s" % m3.group(1))
                    lines = [e["line"] for e in last[-1].events if e["type"] == "log"]
                    return self.send(200, ("\n".join(lines) + "\n").encode(), "text/plain; charset=utf-8")
                if job is None:
                    raise KeyError("not found")
            self.sse(job)

        def sse(self, job: Job):
            self.send_response(200)
            self.send_header("Content-Type", "text/event-stream")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Connection", "close")
            self.end_headers()
            self.close_connection = True
            i = 0
            while True:
                with job.cv:
                    while i >= len(job.events):
                        job.cv.wait(15)
                        if i >= len(job.events):
                            self.wfile.write(b": keepalive\n\n")
                            self.wfile.flush()
                    batch, i = job.events[i:], len(job.events)
                for ev in batch:
                    self.wfile.write(b"data: " + json.dumps(ev).encode() + b"\n\n")
                self.wfile.flush()
                if batch and batch[-1].get("type") == "state" and batch[-1]["state"] in (
                        "done", "failed", "cancelled"):
                    return

    return H


def serve(host: str, port: int, app: App) -> None:
    srv = ThreadingHTTPServer((host, port), make_handler(app))
    srv.daemon_threads = True
    print("cellStudio mock API on http://%s:%d/  (fake data, no tool runs)" % (host, port), flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
