"""The mock must answer with exactly the shapes of the real server (cellTools.ui.server).

Both are started on a local port and driven with the same calls; every JSON body is compared by
key structure, recursively. The first group of calls needs nothing but the python packages of the
``ui`` extra. The second runs the real tools (QC to cluster) and needs the binaries:

    CELLTOOLS_BIN_DIR=<cargo target>/release CELLSTUDIO_TEST_H5=<10x h5> \
        uv run --offline --extra ui --extra umap --with pytest pytest src/cellTools/ui/mock/tests/test_shapes.py
"""
import json
import os
import socket
import subprocess
import tempfile
import threading
import time
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer

import pytest

pytest.importorskip("fastapi")
uvicorn = pytest.importorskip("uvicorn")

from cellTools.ui.mock.server import App, make_handler  # noqa: E402
from cellTools.ui.server import create_app, rengine  # noqa: E402
from cellTools.workflow import Workflow  # noqa: E402

H5 = os.environ.get("CELLSTUDIO_TEST_H5", "")
CHAIN = bool(H5) and os.path.isfile(H5) and bool(os.environ.get("CELLTOOLS_BIN_DIR"))
# maps whose keys are data, not structure
FREE = {"resolved", "rules", "failed_by", "thresholds", "detail", "tool_versions", "warnings",
        "cells_per_group", "contrast_cells", "genes_tested", "significant"}


def free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class Client:
    def __init__(self, base: str):
        self.base = base

    def call(self, method, path, body=None):
        req = urllib.request.Request(self.base + path, method=method, data=json.dumps(body).encode() if body is not None else None,
                                     headers={"Content-Type": "application/json", "Accept-Encoding": "identity"})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.status, r.headers, r.read()
        except urllib.error.HTTPError as e:
            return e.code, e.headers, e.read()

    def json(self, method, path, body=None):
        code, _headers, raw = self.call(method, path, body)
        return code, json.loads(raw)


def _make_pair():
    tmp = tempfile.mkdtemp(prefix="cs-shapes-")
    inp = H5 if H5 else os.path.join(tmp, "in.h5")
    if not H5:
        open(inp, "wb").write(b"not really an h5")
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = inp, os.path.join(tmp, "real")
    port = free_port()
    server = uvicorn.Server(uvicorn.Config(create_app(wf, autosave=False), host="127.0.0.1", port=port, log_level="error"))
    threading.Thread(target=server.run, daemon=True).start()
    mport = free_port()
    mock = ThreadingHTTPServer(("127.0.0.1", mport), make_handler(App(inp, os.path.join(tmp, "mock"), "fresh", 0, 50.0)))
    mock.daemon_threads = True
    threading.Thread(target=mock.serve_forever, daemon=True).start()
    real = Client(f"http://127.0.0.1:{port}")
    for _ in range(100):
        try:
            real.call("GET", "/api/schema")
            break
        except OSError:
            time.sleep(0.1)
    yield real, Client(f"http://127.0.0.1:{mport}")
    server.should_exit = True
    mock.shutdown()


@pytest.fixture(scope="module")
def pair():
    yield from _make_pair()


@pytest.fixture(scope="module")
def pair_markers():
    yield from _make_pair()


def kind(v):
    return "number" if isinstance(v, (int, float)) and not isinstance(v, bool) else type(v).__name__


def diff(a, b, path="$"):
    """List the structural differences of two JSON values (null matches anything)."""
    if a is None or b is None:
        return []
    if isinstance(a, dict) and isinstance(b, dict):
        if path.rsplit(".", 1)[-1] in FREE:
            return []
        out = []
        for k in sorted(set(a) ^ set(b)):
            out.append(f"{path}.{k}: only in {'real' if k in a else 'mock'}")
        for k in sorted(set(a) & set(b)):
            out += diff(a[k], b[k], f"{path}.{k}")
        return out
    if isinstance(a, list) and isinstance(b, list):
        return diff(a[0], b[0], path + "[0]") if a and b else []
    return [] if kind(a) == kind(b) else [f"{path}: real {kind(a)}, mock {kind(b)}"]


def both(pair, method, path, body=None):
    (rc, rb), (mc, mb) = pair[0].json(method, path, body), pair[1].json(method, path, body)
    assert rc == mc, f"{method} {path}: status real {rc} ({rb}), mock {mc} ({mb})"
    problems = diff(rb, mb)
    assert not problems, f"{method} {path}:\n" + "\n".join(problems)
    return rb, mb


def columns(client, path):
    code, _, raw = client.call("GET", path)
    assert code == 200, (path, raw[:200])
    import struct
    (hlen,) = struct.unpack_from("<I", raw)
    head = json.loads(raw[4:4 + hlen])
    assert (4 + hlen) % 4 == 0
    return code, [(c["name"], c["dtype"], "categories" in c) for c in head["columns"]]


def wait(client, jid):
    for _ in range(600):
        _, j = client.json("GET", f"/api/jobs/{jid}")
        if j["state"] not in ("queued", "running"):
            return j
        time.sleep(0.2)
    raise AssertionError("job did not finish")


def events(client, jid):
    code, _, raw = client.call("GET", f"/api/jobs/{jid}/events")
    evs = [json.loads(x[6:]) for x in raw.decode().split("\n\n") if x.startswith("data: ")]
    return code, sorted({tuple(sorted(e)) for e in evs}), evs[-1]


def test_state_independent_endpoints(pair):
    both(pair, "GET", "/api/schema")
    both(pair, "GET", "/api/workflow")
    both(pair, "GET", "/api/workflow/save?fmt=json")
    both(pair, "PUT", "/api/workflow/params", {"phase": "qc", "values": {"mt_prefix": "MT-"}})
    both(pair, "PUT", "/api/workflow/params", {"phase": "qc", "values": {"min_genes": "high"}})
    both(pair, "PUT", "/api/workflow/params", {"phase": "explore", "values": {"seeds": 5}})
    both(pair, "POST", "/api/phases/qc/lock")             # 409: run first
    both(pair, "POST", "/api/phases/features/run")        # 409: run qc before
    both(pair, "GET", "/api/data/qc/cells")               # 404
    both(pair, "GET", "/api/data/qc/umap")                # 404: no layout yet
    both(pair, "POST", "/api/phases/qc/explore")          # 409: run qc first
    both(pair, "GET", "/api/data/qc/decisions")           # 404
    both(pair, "GET", "/api/jobs/j999")                   # 404
    both(pair, "GET", "/api/phases/qc/log")               # 404 before any run
    both(pair, "GET", "/api/phases/zzz/log")              # 404
    r, m = (c.call("GET", "/api/export/script") for c in pair)
    assert r[0] == m[0] == 200 and r[1]["content-type"].startswith("text/x-shellscript") == m[1]["content-type"].startswith("text/x-shellscript")


def test_load_content_and_docs(pair):
    saved = pair[0].call("GET", "/api/workflow/save?fmt=json")[2].decode()
    both(pair, "POST", "/api/workflow/load", {"content": saved, "format": "json"})
    # a fresh outdir: test_real_chain runs in it next, and a fixed path would keep old results (e.g. a sweep)
    other = tempfile.mkdtemp(prefix="cs-shapes-other-")
    both(pair, "POST", "/api/workflow/load", {"content": saved, "format": "json", "outdir": other})
    both(pair, "POST", "/api/workflow/load", {"content": saved})                          # 422: no format
    both(pair, "POST", "/api/workflow/load", {"content": "[1, 2]", "format": "json"})      # 422
    both(pair, "POST", "/api/workflow/load", {"content": "{nope", "format": "json"})       # 422
    both(pair, "POST", "/api/workflow/load", {"content": saved, "path": "/x.json", "format": "json"})   # 422: both
    both(pair, "POST", "/api/workflow/load", {"format": "json"})                           # 422: neither
    both(pair, "POST", "/api/workflow/load", {"content": "# " + "x" * 262144, "format": "yaml"})   # 413
    for rel in ("cellstudio/guide.md", "README.md", "cellstudio/img/02-qc.png", "cellstudio/none.md",
                "%2e%2e/pyproject.toml", "cellstudio/%2e%2e/%2e%2e/pyproject.toml", "setup.py"):
        r, m = (c.call("GET", "/docs/" + rel) for c in pair)
        assert r[0] == m[0], rel
        assert r[1]["content-type"] == m[1]["content-type"] and r[2] == m[2] if r[0] == 200 else True
        if r[0] == 404:
            assert json.loads(m[2])["detail"]


@pytest.mark.skipif(not CHAIN, reason="set CELLSTUDIO_TEST_H5 and CELLTOOLS_BIN_DIR to run the real tools")
def test_real_chain(pair):
    real, mock = pair

    def run(path):
        (rc, rb), (mc, mb) = real.json("POST", path), mock.json("POST", path)
        assert rc == mc == 200, (path, rb, mb)
        assert not diff(rb, mb), (path, diff(rb, mb))
        jr, jm = wait(real, rb["id"]), wait(mock, mb["id"])
        assert jr["state"] == jm["state"] == "done", (path, jr, jm)
        assert not diff(jr, jm), diff(jr, jm)
        er, em = events(real, rb["id"]), events(mock, mb["id"])
        assert er[:2] == em[:2] and er[2] == em[2], (er[:2], em[:2])
        both(pair, "GET", "/api/workflow")

    run("/api/input/fingerprint")
    run("/api/phases/qc/run")
    both(pair, "GET", "/api/data/qc/decisions")
    assert columns(real, "/api/data/qc/cells") == columns(mock, "/api/data/qc/cells")
    run("/api/phases/qc/explore")
    assert columns(real, "/api/data/qc/umap") == columns(mock, "/api/data/qc/umap")
    both(pair, "POST", "/api/phases/qc/lock")
    both(pair, "PUT", "/api/workflow/params", {"phase": "features", "values": {"select_pcs": "asymptote", "use_pcs": "auto-asymptote"}})
    run("/api/phases/features/run")
    both(pair, "GET", "/api/data/features/decisions")
    both(pair, "GET", "/api/data/features/scree")
    both(pair, "POST", "/api/phases/features/lock")
    run("/api/phases/graph/run")
    both(pair, "GET", "/api/data/graph/decisions")
    run("/api/phases/umap/run")
    assert columns(real, "/api/data/umap/embedding")[1][:2] == columns(mock, "/api/data/umap/embedding")[1][:2]
    both(pair, "PUT", "/api/workflow/params", {"phase": "cluster", "values": {"resolution": "auto"}})
    run("/api/phases/cluster/run")
    both(pair, "GET", "/api/data/cluster/decisions")
    both(pair, "GET", "/api/data/cluster/sweep")
    both(pair, "PUT", "/api/workflow/params", {"phase": "explore", "values": {"resolution_step": 0.5, "seeds": 3}})
    both(pair, "PUT", "/api/workflow/params", {"phase": "explore", "values": {"seeds": "many"}})   # 422
    run("/api/phases/cluster/explore")
    both(pair, "GET", "/api/data/cluster/sweep")   # now the explore rows, with stability
    both(pair, "POST", "/api/phases/features/reopen")
    both(pair, "GET", "/api/workflow/save?fmt=json")
    for ph in ("doublets",):
        both(pair, "PUT", "/api/workflow/params", {"phase": ph, "values": {"enabled": True}})
        run(f"/api/phases/{ph}/run")
        assert columns(real, f"/api/data/{ph}/scores") == columns(mock, f"/api/data/{ph}/scores")
        both(pair, "GET", f"/api/data/{ph}/hist")
        both(pair, "GET", f"/api/data/{ph}/decisions")


def _markers_help_has(text: str) -> bool:
    """True when the real cellMarkers-rs --help mentions ``text`` (mast/pseudobulk need a rebuilt binary)."""
    out = subprocess.run([os.path.join(os.environ["CELLTOOLS_BIN_DIR"], "cellMarkers-rs"), "--help"],
                         capture_output=True, text=True, check=False)
    return text in out.stdout + out.stderr


@pytest.mark.skipif(not CHAIN, reason="set CELLSTUDIO_TEST_H5 and CELLTOOLS_BIN_DIR to run the real tools")
def test_real_markers(pair_markers, tmp_path):
    """Markers routes of the real server against the mock, after a real qc -> cluster chain."""
    pair = pair_markers
    real, mock = pair

    def run(path):
        (rc, rb), (mc, mb) = real.json("POST", path), mock.json("POST", path)
        assert rc == mc == 200, (path, rb, mb)
        jr, jm = wait(real, rb["id"]), wait(mock, mb["id"])
        assert jr["state"] == jm["state"] == "done", (path, jr, jm)

    run("/api/input/fingerprint")
    run("/api/phases/qc/run")
    both(pair, "POST", "/api/phases/qc/lock")
    both(pair, "PUT", "/api/workflow/params", {"phase": "features", "values": {"select_pcs": "asymptote", "use_pcs": "auto-asymptote"}})
    run("/api/phases/features/run")
    both(pair, "POST", "/api/phases/features/lock")
    run("/api/phases/graph/run")
    both(pair, "POST", "/api/phases/graph/lock")
    both(pair, "PUT", "/api/workflow/params", {"phase": "cluster", "values": {"resolution": 0.4}})
    run("/api/phases/cluster/run")
    both(pair, "POST", "/api/phases/cluster/lock")
    both(pair, "GET", "/api/data/markers/groups")
    both(pair, "GET", "/api/data/markers/table")      # 404 before the first run
    both(pair, "PUT", "/api/workflow/params", {"phase": "markers", "values": {"contrasts": [{"a": ["0"], "b": ["0"]}]}})   # 422
    both(pair, "PUT", "/api/workflow/params", {"phase": "markers", "values": {"contrasts": [{"a": ["0", "1"], "b": ["2"]}, {"a": ["3"], "b": "rest"}]}})
    both(pair, "PUT", "/api/workflow/params", {"phase": "markers", "values": {"write_all": True, "min_pct": 0.1}})
    run("/api/phases/markers/run")
    both(pair, "GET", "/api/workflow")
    both(pair, "GET", "/api/data/markers/decisions")
    both(pair, "GET", "/api/data/markers/table")
    both(pair, "GET", "/api/data/markers/table?contrast=3+vs+rest&limit=5&offset=2&sort=p_adj&q=a&min_abs_log2fc=0.5&max_p_adj=0.05&min_pct=0.1&direction=up&tested=true")
    both(pair, "GET", "/api/data/markers/table?contrast=nope")   # 404
    both(pair, "GET", "/api/data/markers/table?limit=0")         # 422
    both(pair, "GET", "/api/data/markers/volcano")
    both(pair, "GET", "/api/data/markers/engines")
    both(pair, "GET", "/api/data/markers/dotplot?top=3")
    for c in pair:   # [gene][group], as the contract says
        _, d = c.json("GET", "/api/data/markers/dotplot?top=3")
        assert len(d["mean"]) == len(d["pct"]) == len(d["genes"]) and len(d["mean"][0]) == len(d["groups"])
    both(pair, "GET", "/api/data/markers/dotplot?top=99")        # 422
    for fmt in ("tsv", "csv"):
        (rc, rh, rb), (mc, mh, mb) = (c.call("GET", f"/api/export/markers?fmt={fmt}") for c in pair)
        assert rc == mc == 200 and rh.get("content-type") == mh.get("content-type"), (rh, mh)
        assert rb.split(b"\n", 1)[0] == mb.split(b"\n", 1)[0], (rb[:200], mb[:200])   # same header row
    import h5py
    meta = tmp_path / "meta.tsv"
    with h5py.File(H5, "r") as f:
        barcodes = [b.decode() for b in f["matrix/barcodes"][:]]
    meta.write_text("barcode\tsample\tcondition\n" + "".join(
        f"{b}\tS{i % 3 + 1}\t{'ctrl' if i % 2 else 'treated'}\n" for i, b in enumerate(barcodes)))
    both(pair, "PUT", "/api/workflow/params", {"phase": "markers", "values": {"metadata": str(tmp_path / "missing.tsv")}})   # 422 (the mock rejects paths containing 'missing')
    both(pair, "PUT", "/api/workflow/params", {"phase": "markers", "values": {"metadata": str(meta)}})
    both(pair, "GET", "/api/data/markers/groups?groupby=sample")
    both(pair, "GET", "/api/data/markers/groups?groupby=nope")   # 422
    both(pair, "PUT", "/api/workflow/params", {"phase": "markers", "values": {"groupby": "sample", "contrasts": [
        {"a": ["S1"], "b": ["S2"]}, {"a": ["S1"], "b": "rest", "within": {"column": "condition", "ids": ["ctrl"]}}]}})
    run("/api/phases/markers/run")
    both(pair, "GET", "/api/data/markers/table")
    both(pair, "GET", "/api/data/markers/volcano")
    both(pair, "GET", "/api/data/markers/dotplot?top=3")
    both(pair, "PUT", "/api/workflow/params", {"phase": "markers", "values": {"p_adjust": "holm"}})
    both(pair, "PUT", "/api/workflow/params", {"phase": "markers", "values": {"p_adjust": "bonferroni"}})   # 422
    run("/api/phases/markers/run")
    both(pair, "GET", "/api/data/markers/volcano")
    if not _markers_help_has("--test mast"):
        pytest.skip("cellMarkers-rs --help lacks --test mast: mast/pseudobulk real run not checked (rebuild the binary)")
    # the real server refuses mast with 409 when R or its MAST package is missing: same check as the run route
    mast_missing = rengine.missing("mast")
    if mast_missing is None:
        both(pair, "PUT", "/api/workflow/params", {"phase": "markers", "values": {"test": "mast", "max_cells_per_group": 150}})
        run("/api/phases/markers/run")
        both(pair, "GET", "/api/data/markers/decisions")
    both(pair, "POST", "/api/phases/cluster/reopen")
    both(pair, "GET", "/api/workflow")   # markers is stale
    if mast_missing is not None:
        pytest.skip(f"mast real run not checked: {mast_missing} (Rscript: {rengine.rscript() or 'not found'})")
