"""Mock of the cellStudio API (contract sections 3 and 4), stdlib only.

It keeps a workflow document with the real lock/stale semantics, runs fake jobs that stream log
lines over SSE, and serves plot data from fixtures. No tool is run.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import mimetypes
import re
import statistics
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from . import data
from .state import Conflict, Invalid, MockWorkflow, to_yaml

STATIC = Path(__file__).resolve().parent.parent / "static"
COLUMNS_MIME = "application/x-cellstudio-columns"


class Job:
    def __init__(self, jid: str, phase: str, kind: str):
        self.id, self.phase, self.kind = jid, phase, kind
        self.state, self.exit = "queued", None
        self.started, self.finished = None, None
        self.events: list = []
        self.cv = threading.Condition()
        self.cancel = threading.Event()

    def emit(self, ev: dict) -> None:
        with self.cv:
            self.events.append(ev)
            self.cv.notify_all()

    def set_state(self, state: str) -> None:
        self.state = state
        if state == "running":
            self.started = time.time()
        if state in ("done", "failed", "cancelled"):
            self.finished = time.time()
        self.emit({"type": "state", "state": state})

    def view(self) -> dict:
        return dict(state=self.state, exit=self.exit, phase=self.phase, kind=self.kind,
                    started=self.started, finished=self.finished)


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
        self.decisions: dict[str, dict] = {}
        self.scree = data.make_scree()
        self.sweep = data.make_sweep()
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
        if qc["mt_prefix"] != "mt-":  # the sample is mouse
            warnings.append("no gene matches --mt-prefix %r" % qc["mt_prefix"])
        return dict(schema=1, tool="cellQC-rna", version="0.0.0", phase="qc", resolved=resolved,
                    rules=rules, warnings=warnings,
                    counts=dict(cells_in=self.n, cells_pass=sum(passed), failed_by=fails),
                    diagnostics=dict(thresholds=thr, mt_genes=13))

    def _decisions(self, phase: str) -> dict:
        doc = self.wf.doc
        base = dict(schema=1, phase=phase, resolved={}, rules={}, warnings=[], diagnostics={})
        if phase == "qc":
            return self._qc(doc["qc"])
        if phase == "features":
            s = self.scree
            return {**base, "tool": "cellRNA", "counts": dict(cells_in=self.n, genes_in=32285,
                    genes_kept=19874, hvg=doc["features"]["n_hvg"]),
                    "diagnostics": dict(n_pcs=doc["features"]["n_pcs"], n_pcs_elbow=s["n_pcs_elbow"],
                                        n_pcs_asymptote=s["n_pcs_asymptote"],
                                        n_pcs_jackstraw=s["n_pcs_jackstraw"], pca_stats_tsv="pca_stats.tsv")}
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
                    "diagnostics": dict(threshold_rule="valley", expected_rate=d["expected_doublet_rate"])}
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
                    "counts": dict(cells=self.n),
                    "diagnostics": dict(k=res.get("n_neighbors", g["n_neighbors"]),
                                        n_dims=res.get("use_pcs", up or 50), method=g["method"])}
        if phase == "cluster":
            c = doc["cluster"]
            res, rules = {}, {}
            if c["resolution"] == "auto":
                res["resolution"], rules["resolution"] = 0.6, "finest resolution with mean pairwise ARI >= 0.9"
            return {**base, "tool": "cellCluster", "resolved": res, "rules": rules,
                    "counts": dict(cells=self.n, clusters=9),
                    "diagnostics": dict(modularity=0.74, criterion=self.sweep)}
        return {**base, "tool": "umap", "counts": dict(cells=self.n)}

    def _finish(self, phase: str) -> None:
        dec = self._decisions(phase)
        self.decisions[phase] = dec
        self.wf.mark_run(phase, "%s/%s.zarr" % (self.wf.doc["settings"]["outdir"], phase), dec["resolved"])

    # -- jobs ----------------------------------------------------------------------------
    def start_job(self, phase: str, kind: str) -> Job:
        with self.lock:
            if self.current and self.current.state in ("queued", "running"):
                raise Conflict("job %s (%s) is still running" % (self.current.id, self.current.phase))
            if kind == "run":
                self.wf.check(phase)
                if not self.wf.active(phase):
                    raise Conflict("phase %r is switched off" % phase)
                if self.wf.doc["status"][phase] == "locked":
                    raise Conflict("phase %r is locked; reopen it first" % phase)
                for up in self.wf.upstream(phase):
                    if up not in self.wf.doc["runs"]:
                        raise Conflict("run %r first: %r reads its output" % (up, phase))
            job = Job("j%d" % (len(self.jobs) + 1), phase, kind)
            self.jobs[job.id] = job
            self.current = job
        threading.Thread(target=self._work, args=(job,), daemon=True).start()
        return job

    def _lines(self, job: Job) -> list:
        wf = self.wf.doc
        if job.kind == "fingerprint":
            return ["sha256 of %s" % wf["settings"]["input"], "read 64 MiB", "read 128 MiB", "read 192 MiB",
                    "done"]
        if job.kind == "explore":
            return ["cellCluster --mode sweep --resolution-min 0.2 --resolution-max 2.0"] + [
                "resolution %.1f: %d clusters, mean ARI %.2f" % (r["resolution"], r["clusters"],
                                                                 r["mean_pairwise_ari"]) for r in self.sweep]
        tool = dict(qc="cellQC-rna", features="cellRNA", doublets="cellDoublet-rna", graph="cellNeighbors",
                    umap="umap-learn", cluster="cellCluster")[job.phase]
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
                elif job.kind == "explore":
                    self.decisions["cluster.explore"] = dict(criterion=self.sweep)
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
        need = dict(features="features", doublets="doublets", cluster="cluster", umap="umap")
        explored = (phase, name) == ("cluster", "sweep") and "cluster.explore" in self.decisions
        if not explored and (phase not in need or need[phase] not in runs):
            raise KeyError("run %r first" % phase)
        if (phase, name) == ("features", "scree"):
            return "application/json", json.dumps(self.scree["rows"]).encode()
        if (phase, name) == ("doublets", "hist"):
            return "application/json", json.dumps(self.hist).encode()
        if (phase, name) == ("doublets", "scores"):
            t = self.hist["threshold"]
            return COLUMNS_MIME, data.encode_columns(self.n, [
                ("score", "float32", self.scores), ("predicted", "uint8", [int(s >= t) for s in self.scores])])
        if (phase, name) == ("cluster", "sweep"):
            return "application/json", json.dumps(self.sweep).encode()
        if (phase, name) == ("umap", "embedding"):
            u, c = self.umap, self.cells
            cols = [("x", "float32", u["x"]), ("y", "float32", u["y"]),
                    ("cluster", "uint16", u["cluster"], u["categories"]),
                    ("total_counts", "float32", c["total_counts"]), ("n_genes", "float32", c["n_genes"]),
                    ("pct_mt", "float32", c["pct_mt"]), ("pass_qc", "uint8", self.qc_pass or [1] * self.n)]
            return COLUMNS_MIME, data.encode_columns(self.n, cols)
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
                    return self.json(dict(schema=s["schema"], phases=s["phases"], status_labels=s["status_labels"]))
                if (method, p) == ("GET", "workflow"):
                    v = wf.view()
                    v["job"] = app.current.view() | {"id": app.current.id} if app.current and \
                        app.current.state in ("queued", "running") else None
                    return self.json(v)
                if (method, p) == ("PUT", "workflow/params"):
                    b = self.body()
                    wf.set(b.get("phase", ""), b.get("values") or {})
                    return self.json(wf.view())
                if (method, p) == ("POST", "workflow/load"):
                    b = self.body()
                    try:
                        text = Path(b["path"]).read_text()
                        doc = json.loads(text)
                    except (OSError, KeyError) as e:
                        raise Invalid("cannot read %s: %s" % (b.get("path"), e))
                    except ValueError:
                        raise Invalid("the mock reads JSON files only (the real server reads yaml too)")
                    wf.load(doc, b.get("input"), b.get("outdir"))
                    return self.json(wf.view())
                if (method, p) == ("GET", "workflow/save"):
                    fmt = (q.get("fmt") or ["yaml"])[0]
                    doc = wf.shared()
                    if fmt == "json":
                        return self.send(200, (json.dumps(doc, indent=2) + "\n").encode(), "application/json",
                                         {"Content-Disposition": 'attachment; filename="workflow.json"'})
                    return self.send(200, to_yaml(doc).encode(), "application/x-yaml",
                                     {"Content-Disposition": 'attachment; filename="workflow.yaml"'})
                if (method, p) == ("POST", "input/fingerprint"):
                    return self.json(dict(id=app.start_job("input", "fingerprint").id), 202)
                m = re.fullmatch(r"phases/(\w+)/(run|lock|reopen|explore)", p)
                if method == "POST" and m:
                    phase, act = m.groups()
                    if act == "run":
                        return self.json(dict(id=app.start_job(phase, "run").id), 202)
                    if act == "explore":
                        if phase != "cluster":
                            raise Invalid("only cluster has an explore sweep")
                        return self.json(dict(id=app.start_job(phase, "explore").id), 202)
                    if app.current and app.current.state == "running":
                        raise Conflict("a job is running")
                    wf.lock(phase) if act == "lock" else wf.reopen(phase)
                    return self.json(wf.view())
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
                m2 = re.fullmatch(r"data/(\w+)/(\w+)", p)
                if method == "GET" and m2:
                    ctype, body = app.plot_data(*m2.groups())
                    return self.send(200, body, ctype, gz=True)
                if (method, p) == ("GET", "export/script"):
                    return self.send(200, app.export_script().encode(), "text/x-shellscript")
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
