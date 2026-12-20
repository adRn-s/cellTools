"""cellStudio backend: every endpoint against stub tools, the columns format, and one real run."""
import json
import os
import shutil
import signal
import sys
import time
from pathlib import Path

import pytest

pytest.importorskip("pydantic")
pytest.importorskip("yaml")
pytest.importorskip("fastapi")
pytest.importorskip("httpx")
np = pytest.importorskip("numpy")

from fastapi.testclient import TestClient  # noqa: E402

from cellTools.ui.server import create_app  # noqa: E402
from cellTools.ui.server.core import make_workflow  # noqa: E402
from cellTools.ui.server.data import Column, decode_columns, encode_columns  # noqa: E402
from cellTools.ui.server.jobs import JobRunner, tool_env  # noqa: E402
from cellTools.workflow import Workflow  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
H5_REL = ("data/martzloff/resources/raw_data/counts_EU056361/SCF-GFP_mouse_digest_cells/outs/"
          "filtered_feature_bc_matrix.h5")

# A stand-in for every tool: writes its output store, the files the real tool writes, and a
# decisions.json like the contract says. STUB_MODE: sleep (hang, with a child), fail, nodecisions.
STUB = f"""#!{sys.executable}
import json, os, subprocess, sys, time
from pathlib import Path
tool = os.path.basename(sys.argv[0])
a = sys.argv[1:]
def opt(name):
    return a[a.index(name) + 1] if name in a else None
mode = os.environ.get("STUB_MODE", "")
if os.environ.get("STUB_COUNT"):
    open(os.environ["STUB_COUNT"], "a").write(tool + "\\n")
if mode == "sleep":
    child = subprocess.Popen(["sleep", "60"])
    Path(os.environ["STUB_PIDS"]).write_text(f"{{os.getpid()}} {{child.pid}}")
    print("started", flush=True)
    time.sleep(60)
if mode == "fail":
    print("boom", file=sys.stderr)
    sys.exit(2)
store = Path(opt("-o") or opt("-i"))
store.mkdir(parents=True, exist_ok=True)
(store / "zarr.json").write_text("{{}}")
resolved, counts, diag, phase = {{}}, {{}}, {{}}, None
if tool == "cellQC-rna":
    phase, resolved = "qc", {{"min_genes": 851.6}}
    diag = {{"thresholds": {{"min_genes": float(opt("--min-genes") or 200), "max_pct_mt": 20.0}}}}
    with open(opt("--table"), "w") as f:
        f.write("barcode\\ttotal_counts\\tn_genes_by_counts\\tpct_counts_mt\\tpass_qc\\n")
        for i in range(20):
            f.write(f"C{{i}}-1\\t{{1000 + i}}\\t{{500 + i}}\\t{{i / 2}}\\t{{'true' if i % 5 else 'false'}}\\n")
elif tool == "cellRNA":
    phase = "features"
    tsv = str(store) + ".pca_stats.tsv"
    Path(tsv).write_text("pc\\tvariance_ratio\\tcum_variance_ratio\\tis_elbow\\tjackstraw_p\\tjackstraw_stat\\t"
                         "selected_jackstraw\\n1\\t0.05\\t0.05\\tfalse\\tNA\\tNA\\tNA\\n2\\t0.04\\t0.09\\ttrue\\t0.01\\t1\\ttrue\\n")
    diag = {{"pca_stats_tsv": tsv}}
elif tool == "cellNeighbors":
    phase, resolved = "graph", {{"n_neighbors": 17, "use_pcs": 12}}
elif tool == "cellCluster":
    phase = "cluster"
    rows = [{{"resolution": 0.2, "clusters": 3, "mean_pairwise_ari": 0.97, "modularity": 0.8}},
            {{"resolution": 0.4, "clusters": 5, "mean_pairwise_ari": 0.91, "modularity": 0.7}}]
    diag = {{"criterion": rows}}
    if "--mode" not in a:
        resolved = {{"resolution": 0.4}}
if mode != "nodecisions":
    name = store.name.removesuffix(".zarr")
    out = store.with_name(f"{{name}}.{{tool}}.decisions.json")
    out.write_text(json.dumps({{"schema": 1, "tool": tool, "phase": phase, "resolved": resolved, "rules": {{}},
                               "counts": counts, "warnings": ["stub warning"], "diagnostics": diag}}))
print(tool, "ok")
"""


@pytest.fixture
def stub_bin(tmp_path):
    d = tmp_path / "stubbin"
    d.mkdir()
    for tool in ("cellQC-rna", "cellRNA", "cellDoublet-rna", "cellNeighbors", "cellCluster"):
        p = d / tool
        p.write_text(STUB)
        p.chmod(0o755)
    return d


@pytest.fixture
def make_client(tmp_path, stub_bin, monkeypatch):
    def make(cache_size_gb=None, **env):
        h5 = tmp_path / "in.h5"
        h5.write_bytes(b"not really an h5 file")
        wf = Workflow()
        wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
        e = dict(os.environ, PATH=f"{stub_bin}{os.pathsep}{os.environ['PATH']}", **env)
        kw = {} if cache_size_gb is None else dict(cache_size_gb=cache_size_gb)
        return TestClient(create_app(wf, runner=JobRunner(env=e), **kw)), wf
    return make


def wait_job(client, job, timeout=60):
    t0 = time.time()
    while time.time() - t0 < timeout:
        info = client.get(f"/api/jobs/{job['id']}").json()
        if info["state"] in ("done", "failed", "cancelled"):
            return info
        time.sleep(0.05)
    raise AssertionError(f"job still {info['state']}")


def run(client, phase, timeout=60):
    r = client.post(f"/api/phases/{phase}/run")
    assert r.status_code == 200, r.text
    return wait_job(client, r.json(), timeout)


# ---- state, schema, parameters -----------------------------------------------------------------
def test_schema_and_state(make_client):
    c, _ = make_client()
    s = c.get("/api/schema").json()
    assert s["phases"] == ["qc", "features", "doublets", "graph", "umap", "cluster", "markers"]
    assert "default" in s["status_labels"]
    flags = {f["name"]: f for f in s["fields"]["qc"]}
    assert flags["mt_prefix"]["flag"] == "--mt-prefix" and flags["mt_prefix"]["guide"]
    assert "Workflow" in s["schema"]["title"]
    st = c.get("/api/workflow").json()
    assert st["status"]["qc"] == "open" and st["input_ok"] is True
    assert st["is_current"]["qc"] is False and st["runs"] == {} and st["parameters"]["qc"]["mt_prefix"] == "MT-"
    assert st["running_job"] is None


def test_set_params_errors(make_client):
    c, wf = make_client()
    r = c.put("/api/workflow/params", json=dict(phase="qc", values=dict(mt_prefix="mt-")))
    assert r.status_code == 200 and r.json()["parameters"]["qc"]["mt_prefix"] == "mt-"
    assert c.put("/api/workflow/params", json=dict(phase="qc", values=dict(min_genes="many"))).status_code == 422
    r = c.put("/api/workflow/params", json=dict(phase="qc", values=dict(nope=1, mt_prefix="x")))
    assert r.status_code == 422 and wf.qc.mt_prefix == "mt-"  # nothing applied
    assert c.put("/api/workflow/params", json=dict(phase="zzz", values={})).status_code == 404
    assert c.put("/api/workflow/params", json=dict(phase="settings", values=dict(seed=7))).status_code == 200
    assert wf.settings.seed == 7
    r = c.put("/api/workflow/params", json=dict(phase="settings", values=dict(seed="random")))
    assert r.status_code == 200 and isinstance(wf.settings.seed, int) and 0 <= wf.settings.seed < 2**32
    drawn = wf.settings.seed
    assert c.put("/api/workflow/params", json=dict(phase="settings", values=dict(seed="abc"))).status_code == 422
    assert wf.settings.seed == drawn
    assert c.put("/api/workflow/params", json=dict(phase="settings", values=dict(verbosity="low"))).status_code == 200
    assert wf.settings.verbosity == "low"
    assert c.put("/api/workflow/params", json=dict(phase="settings", values=dict(verbosity="loud"))).status_code == 422
    assert wf.settings.verbosity == "low"
    assert c.put("/api/workflow/params", json=dict(phase="settings", values=dict(input="x"))).status_code == 422
    r = c.put("/api/workflow/params", json=dict(phase="explore", values=dict(resolution_max=1.5)))
    assert r.status_code == 200 and wf.explore.cluster.resolution_max == 1.5


# ---- running, locking, autosave ----------------------------------------------------------------
def test_run_lock_reopen(make_client, tmp_path):
    c, wf = make_client()
    assert c.post("/api/phases/features/run").status_code == 409  # qc not run
    info = run(c, "qc")
    assert info["state"] == "done" and info["exit"] == 0 and info["phase"] == "qc"
    st = c.get("/api/workflow").json()
    assert st["runs"]["qc"]["resolved"] == {"min_genes": 851.6}
    assert st["is_current"]["qc"] and st["warnings"]["qc"] == ["stub warning"]
    assert (tmp_path / "out" / "workflow.yaml").is_file()
    assert Workflow.load(tmp_path / "out" / "workflow.yaml").runs["qc"].resolved == {"min_genes": 851.6}
    assert c.post("/api/phases/features/lock").status_code == 409  # not run
    r = c.post("/api/phases/qc/lock")
    assert r.status_code == 200 and r.json()["status"]["qc"] == "locked"
    # locked phase: edits and runs are refused
    assert c.put("/api/workflow/params", json=dict(phase="qc", values=dict(mt_prefix="mt-"))).status_code == 409
    assert c.post("/api/phases/qc/run").status_code == 409
    r = c.post("/api/phases/qc/reopen")
    assert r.status_code == 200 and r.json()["status"]["qc"] == "open"
    assert c.post("/api/phases/zzz/lock").status_code == 404
    assert c.post("/api/phases/umap/run").status_code == 409  # graph not run yet
    assert wf.status["qc"] == "open"


def test_lock_reopen_while_unrelated_job_runs(make_client):
    from cellTools.ui.server.jobs import Job

    c, _ = make_client()
    for phase in ("qc", "features"):
        run(c, phase)
    assert c.post("/api/phases/qc/lock").status_code == 200
    runner = c.app.state.session.runner
    job = Job("run", "graph", [])
    job.state = "running"
    runner.jobs[job.id] = job
    # graph reads features and qc: neither may be reopened under it, locking features (its input) is harmless
    assert c.post("/api/phases/qc/reopen").status_code == 409
    assert c.post("/api/phases/features/lock").status_code == 200
    assert c.post("/api/phases/features/reopen").status_code == 409
    # a job that does not read the phase does not block it
    job.phase = "qc"
    assert c.post("/api/phases/features/reopen").status_code == 200
    assert c.post("/api/phases/qc/lock").status_code == 409  # its own running phase
    job.state = "done"


def test_full_chain_with_copies_and_resolved(make_client, tmp_path):
    c, _ = make_client()
    for phase in ("qc", "features", "graph", "cluster"):
        assert run(c, phase)["state"] == "done"
        assert c.post(f"/api/phases/{phase}/lock").status_code == 200  # umap is display only: no need
    out = tmp_path / "out"
    assert (out / "04_graph.zarr" / "zarr.json").is_file() and (out / "05_cluster.zarr").is_dir()
    assert not (out / "05_cluster.zarr" / "04_graph.zarr").exists()
    st = c.get("/api/workflow").json()
    assert st["tool_versions"]["cellTools"]  # recorded with the runs, goes into the saved file
    assert st["runs"]["graph"]["resolved"] == {"n_neighbors": 17, "use_pcs": 12}
    assert st["runs"]["cluster"]["resolved"] == {"resolution": 0.4}
    assert st["status"]["graph"] == "locked" and st["status"]["cluster"] == "locked"
    # decisions endpoint and scree
    assert c.get("/api/data/graph/decisions").json()["resolved"]["use_pcs"] == 12
    scree = c.get("/api/data/features/scree").json()
    assert scree[1]["pc"] == 2 and scree[1]["is_elbow"] is True and scree[0]["jackstraw_p"] is None
    assert c.get("/api/data/cluster/sweep").json()[1]["clusters"] == 5
    # a second run of a reopened phase replaces the old copy instead of nesting it
    c.post("/api/phases/cluster/reopen")
    assert run(c, "cluster")["state"] == "done"
    assert not (out / "05_cluster.zarr" / "04_graph.zarr").exists()
    assert not (out / "05_cluster.zarr" / "05_cluster.zarr").exists()


def test_log_says_what_the_tool_decided(make_client, tmp_path):
    c, _ = make_client()
    assert run(c, "qc")["state"] == "done"
    lines = (tmp_path / "out" / "logs" / "qc.log").read_text().splitlines()
    assert "-- cellQC-rna: what it decided --" in lines
    assert "resolved min_genes = 851.6" in lines
    assert "warning: stub warning" in lines


def test_missing_decisions_is_a_warning(make_client):
    c, _ = make_client(STUB_MODE="nodecisions")
    r = c.post("/api/phases/qc/run")
    info = wait_job(c, r.json())
    assert info["state"] == "done"
    st = c.get("/api/workflow").json()
    assert st["runs"]["qc"]["resolved"] == {}
    assert "no decisions.json" in st["warnings"]["qc"][0]
    assert c.get("/api/data/qc/decisions").status_code == 404


def test_failed_job(make_client):
    c, _ = make_client(STUB_MODE="fail")
    job = c.post("/api/phases/qc/run").json()
    info = wait_job(c, job)
    assert info["state"] == "failed" and info["exit"] == 2
    assert c.get("/api/workflow").json()["runs"] == {}
    assert c.post(f"/api/jobs/{job['id']}/cancel").status_code == 409
    assert c.get("/api/jobs/nope").status_code == 404


def test_phase_log_survives_the_job(make_client, tmp_path):
    c, _ = make_client(STUB_MODE="fail")
    assert c.get("/api/phases/qc/log").status_code == 404 and c.get("/api/phases/zzz/log").status_code == 404
    job = c.post("/api/phases/qc/run").json()
    wait_job(c, job)
    r = c.get("/api/phases/qc/log")
    assert r.status_code == 200 and r.headers["content-type"].startswith("text/plain")
    assert r.text and r.text == (tmp_path / "out" / "logs" / "qc.log").read_text()
    assert r.text.splitlines() == c.app.state.session.runner.jobs[job["id"]].lines


def test_cancel_kills_process_group_and_one_job_at_a_time(make_client, tmp_path):
    pids = tmp_path / "pids"
    c, _ = make_client(STUB_MODE="sleep", STUB_PIDS=str(pids))
    job = c.post("/api/phases/qc/run").json()
    t0 = time.time()
    while not pids.exists() and time.time() - t0 < 30:
        time.sleep(0.05)
    parent, child = map(int, pids.read_text().split())
    assert c.post("/api/phases/qc/run").status_code == 409
    assert c.post("/api/input/fingerprint").status_code == 409
    assert c.post("/api/phases/cluster/explore").status_code == 409
    assert c.get("/api/workflow").json()["running_job"] == job["id"]
    assert c.post(f"/api/jobs/{job['id']}/cancel").json()["id"] == job["id"]
    info = wait_job(c, job)
    assert info["state"] == "cancelled"
    time.sleep(0.2)
    assert not _alive(parent) and not _alive(child)
    assert c.get("/api/workflow").json()["runs"] == {}
    assert c.post("/api/phases/qc/run").status_code == 200  # free again
    os.kill(parent, signal.SIGKILL) if _alive(parent) else None


def _alive(pid):
    """Running (a zombie waiting for its parent to reap it does not count)."""
    try:
        return Path(f"/proc/{pid}/stat").read_text().split(")")[1].split()[0] != "Z"
    except OSError:
        return False


def test_sse_events(make_client):
    c, _ = make_client()
    job = c.post("/api/phases/qc/run").json()
    events = []
    with c.stream("GET", f"/api/jobs/{job['id']}/events") as r:
        assert r.headers["content-type"].startswith("text/event-stream")
        for line in r.iter_lines():
            if line.startswith("data: "):
                events.append(json.loads(line[6:]))
    assert events[0] == {"type": "state", "state": "queued"}
    assert events[-1] == {"type": "state", "state": "done"}
    logs = [e["line"] for e in events if e["type"] == "log"]
    assert logs[0].startswith("$ cellQC-rna") and "cellQC-rna ok" in logs
    assert {"type": "state", "state": "running"} in events
    # a late reader gets the same history
    with c.stream("GET", f"/api/jobs/{job['id']}/events") as r:
        late = [json.loads(x[6:]) for x in r.iter_lines() if x.startswith("data: ")]
    assert late == events


def test_fingerprint_job(make_client):
    c, wf = make_client()
    info = wait_job(c, c.post("/api/input/fingerprint").json())
    assert info["state"] == "done"
    assert len(wf.settings.input_sha256) == 64 and wf.settings.input_bytes == len(b"not really an h5 file")
    assert any(d.action == "fingerprint" for d in wf.decisions)
    assert c.get("/api/workflow").json()["input_ok"] is True
    Path(wf.settings.input).write_bytes(b"changed")
    assert c.get("/api/workflow").json()["input_ok"] is False
    assert c.post("/api/phases/qc/run").status_code == 409


def test_explore_job(make_client, tmp_path):
    c, _ = make_client()
    assert c.post("/api/phases/cluster/explore").status_code == 409  # no graph
    for phase in ("qc", "features", "graph"):
        run(c, phase)
    info = wait_job(c, c.post("/api/phases/cluster/explore").json())
    assert info["state"] == "done" and info["phase"] == "cluster"
    assert (tmp_path / "out" / "explore" / "cluster_sweep.zarr").is_dir()
    assert "cluster" not in c.get("/api/workflow").json()["runs"]  # exploring never marks a run
    assert c.get("/api/data/cluster/sweep").json()[0]["mean_pairwise_ari"] == 0.97
    assert c.post("/api/phases/graph/explore").status_code in (404, 405, 409, 422)


UMAP_STUB = """
import sys
import numpy as np
import zarr
g = zarr.open_group(sys.argv[1], mode="w")  # the cellRNA stub left an empty store
bc = [f"C{i}-1" for i in range(19, -1, -1) if i != 3]  # reversed, one cell short: the join is by barcode
obs = g.create_group("obs")
obs.attrs["_index"] = "_index"
obs.create_array("_index", data=np.array(bc, dtype=str))
xy = np.array([[int(b[1:].split("-")[0]), 0] for b in bc], dtype=np.float32)  # x = cell number
g.create_group("obsm").create_array("X_umap", data=xy)
"""


@pytest.fixture
def qc_view_client(make_client, tmp_path, monkeypatch):
    pytest.importorskip("zarr")
    from cellTools.workflow import commands
    script = tmp_path / "umap_stub.py"
    script.write_text(UMAP_STUB)
    monkeypatch.setattr(commands, "UMAP_MODULE", ["python3", str(script)])
    return make_client()


def _removed(c):
    header, cols = decode_columns(c.get("/api/data/qc/umap").content)
    return header, cols, dict(zip(cols["x"].astype(int).tolist(), cols["removed_by"].tolist()))


def test_qc_view_layout_and_join(qc_view_client, tmp_path):
    c, _ = qc_view_client
    assert c.post("/api/phases/qc/explore").status_code == 409  # qc not run
    assert c.get("/api/data/qc/umap").status_code == 404
    assert c.get("/api/workflow").json()["qc_view"] is None
    run(c, "qc")
    c.put("/api/workflow/params", json=dict(phase="qc", values=dict(min_genes=505)))
    run(c, "qc")
    assert c.get("/api/data/qc/umap").status_code == 404  # still no layout
    info = wait_job(c, c.post("/api/phases/qc/explore").json())
    assert info["state"] == "done" and info["kind"] == "explore" and info["phase"] == "qc"
    out = tmp_path / "out"
    assert (out / "explore" / "qc_view.zarr").is_dir() and (out / "explore" / "qc_view.json").is_file()
    st = c.get("/api/workflow").json()
    assert st["qc_view"]["current"] is True and st["qc_view"]["finished"]
    assert st["runs"].keys() == {"qc"}  # exploring never marks a run
    header, cols, by = _removed(c)
    assert [m["name"] for m in header["columns"]] == ["x", "y", "removed_by", "total_counts", "n_genes", "pct_mt", "complexity"]
    assert header["columns"][2]["categories"][:2] == ["pass", "min_genes"] and len(header["columns"][2]["categories"]) == 9
    assert header["n"] == 19 and 3 not in by  # cell 3 is not in the layout
    assert {i for i, v in by.items() if v} == {0, 1, 2, 4}  # n_genes = 500 + i < 505
    assert set(by.values()) == {0, 1}
    assert cols["n_genes"][cols["x"].argmax()] == 519  # metrics follow the barcode, not the row
    # a new gate and a new qc run recolour the same layout: no layout job, store untouched
    layout_mtime = (out / "explore" / "qc_view.zarr").stat().st_mtime_ns
    c.put("/api/workflow/params", json=dict(phase="qc", values=dict(min_genes=510)))
    run(c, "qc")
    _, _, by2 = _removed(c)
    assert {i for i, v in by2.items() if v} == {0, 1, 2, 4, 5, 6, 7, 8, 9}
    assert (out / "explore" / "qc_view.zarr").stat().st_mtime_ns == layout_mtime
    assert c.get("/api/workflow").json()["qc_view"]["current"] is True


def test_qc_view_goes_stale_with_the_seed_and_failure_leaves_nothing(qc_view_client, tmp_path, monkeypatch):
    c, wf = qc_view_client
    run(c, "qc")
    wait_job(c, c.post("/api/phases/qc/explore").json())
    assert c.get("/api/workflow").json()["qc_view"]["current"] is True
    wf.settings.seed = wf.settings.seed + 1
    assert c.get("/api/workflow").json()["qc_view"]["current"] is False
    from cellTools.workflow import commands
    monkeypatch.setattr(commands, "UMAP_MODULE", ["python3", "-c", "import sys; sys.exit(3)"])
    assert wait_job(c, c.post("/api/phases/qc/explore").json())["state"] == "failed"
    assert c.get("/api/workflow").json()["qc_view"] is None  # a failed run never looks done


def test_removed_by_rule():
    from cellTools.ui.server.data import REMOVED_BY, removed_by
    m = dict(total_counts=np.array([100, 100, 100, 100, np.nan], np.float32),
             n_genes=np.array([50, 50, 50, 5, 50], np.float32),
             pct_mt=np.array([1, 20, 5, 30, 1], np.float32),
             complexity=np.array([.5] * 5, np.float32))
    codes = removed_by(m, dict(min_genes=10, max_pct_mt=20, min_counts=None, max_counts=1000))
    # strict max_pct_mt: 20 is removed; two gates fail -> several; NaN counts fail max_counts
    assert [REMOVED_BY[i] for i in codes] == ["pass", "max_pct_mt", "pass", "several", "max_counts"]
    assert removed_by(m, {}).tolist() == [0] * 5  # every gate off


# ---- files -------------------------------------------------------------------------------------
def test_save_load_export(make_client, tmp_path):
    c, wf = make_client()
    c.put("/api/workflow/params", json=dict(phase="qc", values=dict(mt_prefix="mt-")))
    y = c.get("/api/workflow/save?fmt=yaml")
    assert y.status_code == 200 and "mt_prefix: mt-" in y.text and "threads" not in y.text and "verbosity" not in y.text
    j = c.get("/api/workflow/save?fmt=json").json()
    assert j["qc"]["mt_prefix"] == "mt-" and "threads" not in j["settings"] and "verbosity" not in j["settings"]
    assert c.get("/api/workflow/save?fmt=xml").status_code == 422
    sc = c.get("/api/export/script")
    assert sc.headers["content-type"].startswith("text/x-shellscript")
    assert "cellQC-rna" in sc.text and "--mt-prefix mt-" in sc.text
    saved = tmp_path / "saved.yaml"
    saved.write_text(y.text)
    other = Workflow.load(saved)
    other.qc.mt_prefix = "MT-"
    other.settings.input = wf.settings.input
    other.save(tmp_path / "other.json")
    r = c.post("/api/workflow/load", json=dict(path=str(saved)))
    assert r.status_code == 200 and r.json()["parameters"]["qc"]["mt_prefix"] == "mt-"
    assert c.post("/api/workflow/load", json=dict(path=str(tmp_path / "none.yaml"))).status_code == 404
    bad = tmp_path / "bad.yaml"
    bad.write_text("format: 99\n")
    assert c.post("/api/workflow/load", json=dict(path=str(bad))).status_code == 422
    # fingerprint mismatch
    wf.settings.input_sha256 = "0" * 64
    wf.save(tmp_path / "fp.yaml")
    r = c.post("/api/workflow/load", json=dict(path=str(tmp_path / "fp.yaml")))
    assert r.status_code == 409 and "fingerprint" in r.json()["detail"]
    # input / outdir replace the saved ones
    other_in = tmp_path / "other.h5"
    other_in.write_bytes(b"x")
    wf2 = Workflow()
    wf2.save(tmp_path / "empty.yaml")
    r = c.post("/api/workflow/load", json=dict(path=str(tmp_path / "empty.yaml"), input=str(other_in), outdir=str(tmp_path / "o2")))
    assert r.json()["settings"]["input"] == str(other_in)
    assert (tmp_path / "o2" / "workflow.yaml").is_file()


def test_load_uploaded_content(make_client, tmp_path):
    c, wf = make_client()
    run(c, "qc")
    assert c.post("/api/phases/qc/lock").status_code == 200
    texts = {"yaml": c.get("/api/workflow/save?fmt=yaml").text, "json": c.get("/api/workflow/save?fmt=json").text}
    load = "/api/workflow/load"
    # the same file from the browser: the locked phase and its run come back, the store is on disk
    for fmt, text in texts.items():
        r = c.post(load, json=dict(content=text, format=fmt))
        assert r.status_code == 200 and r.json()["status"]["qc"] == "locked" and "qc" in r.json()["runs"]
    # input / outdir replace the saved ones, as for a path
    other_in = tmp_path / "other.h5"
    other_in.write_bytes(b"x")
    r = c.post(load, json=dict(content=texts["yaml"], format="yaml", input=str(other_in), outdir=str(tmp_path / "o2")))
    assert r.status_code == 200 and r.json()["settings"]["input"] == str(other_in)
    assert r.json()["settings"]["outdir"] == str(tmp_path / "o2")
    # a store that is gone: the run is dropped and the locked phase goes stale
    store = Path(wf.runs["qc"].output)
    if store.is_symlink():  # with the cache on, the visible store is a link into <outdir>/cache/
        store.unlink()
    else:
        shutil.rmtree(store)
    r = c.post(load, json=dict(content=texts["yaml"], format="yaml"))
    assert r.status_code == 200 and r.json()["status"]["qc"] == "stale" and r.json()["runs"] == {}
    # the input's fingerprint is checked
    data = json.loads(texts["json"])
    data["settings"]["input_sha256"] = "0" * 64
    r = c.post(load, json=dict(content=json.dumps(data), format="json"))
    assert r.status_code == 409 and "fingerprint" in r.json()["detail"] and "uploaded file" in r.json()["detail"]
    # errors
    assert c.post(load, json=dict(content=texts["yaml"])).status_code == 422                        # no format
    assert c.post(load, json=dict(content="a: 1", format="xml")).status_code == 422
    assert c.post(load, json=dict(content="a: 1", format="yaml", path="x.yaml")).status_code == 422  # both
    assert c.post(load, json=dict(format="yaml")).status_code == 422                                # neither
    for text, fmt in (("[1, 2]", "yaml"), ("{not json", "json"), ("format: 99\n", "yaml"), ("qc: {nope: 1}", "yaml")):
        r = c.post(load, json=dict(content=text, format=fmt))
        assert r.status_code == 422 and r.json()["detail"].startswith("uploaded file"), (text, r.text)
    r = c.post(load, json=dict(content="# " + "x" * (256 * 1024), format="yaml"))
    assert r.status_code == 413
    assert c.get("/api/workflow").json()["status"]["qc"] == "stale"   # none of the failures replaced the workflow


def test_make_workflow_resumes_autosave(tmp_path):
    h5 = tmp_path / "a.h5"
    h5.write_bytes(b"1")
    wf = make_workflow(str(h5), str(tmp_path / "o"))
    assert wf.settings.input == str(h5)
    wf.qc.mt_prefix = "mt-"
    (tmp_path / "o").mkdir()
    wf.save(tmp_path / "o" / "workflow.yaml")
    assert make_workflow(str(h5), str(tmp_path / "o")).qc.mt_prefix == "mt-"


# ---- landing: no workflow until the user picks ----------------------------------------------------
def test_session_picks_modality_once_and_guards_the_rest(tmp_path):
    h5, bad = tmp_path / "a.h5", tmp_path / "a.txt"
    h5.write_bytes(b"1")
    bad.write_bytes(b"1")
    c = TestClient(create_app(None, outdir=tmp_path / "o", threads=3))
    info = c.get("/api/session").json()
    assert info["modality"] is None and [m["name"] for m in info["modalities"]] == ["rna", "atac", "multiome"]
    assert info["modalities"][0]["input_suffixes"] == [".h5"]
    assert c.get("/api/workflow").status_code == 409          # nothing to show before the pick
    assert c.post("/api/session", json=dict(modality="nope", input=str(h5))).status_code == 422
    assert c.post("/api/session", json=dict(modality="rna", input=str(tmp_path / "missing.h5"))).status_code == 422
    assert c.post("/api/session", json=dict(modality="rna", input=str(bad))).status_code == 422
    assert c.get("/api/session").json()["modality"] is None   # failed picks leave no session
    r = c.post("/api/session", json=dict(modality="rna", input=str(h5)))
    assert r.status_code == 200 and r.json()["modality"] == "rna"
    wf = c.get("/api/workflow").json()
    assert wf["settings"]["input"] == str(h5) and wf["settings"]["threads"] == 3
    assert c.get("/api/schema").json()["modality"] == "rna"
    assert (tmp_path / "o" / "workflow.yaml").is_file()
    assert c.post("/api/session", json=dict(modality="rna", input=str(h5))).status_code == 409


# ---- plot data ---------------------------------------------------------------------------------
def test_columns_round_trip_and_alignment():
    cols = [Column("a", np.arange(7, dtype=np.float32) / 3), Column("flag", np.array([1, 0, 1, 1, 0, 0, 1], dtype=np.uint8)),
            Column("cluster", np.array([0, 1, 2, 2, 1, 0, 0], dtype=np.uint16), ["0", "1", "2"])]
    body = encode_columns(cols)
    header, got = decode_columns(body)
    assert header["n"] == 7 and header["columns"][2]["categories"] == ["0", "1", "2"]
    assert all(m["offset"] % 4 == 0 for m in header["columns"])
    assert (4 + int.from_bytes(body[:4], "little")) % 4 == 0
    for col in cols:
        assert np.array_equal(got[col.name], col.values)
    with pytest.raises(ValueError):
        encode_columns([Column("x", np.zeros(3, dtype=np.float64))])


def test_data_qc_cells_gzip(make_client):
    c, _ = make_client()
    assert c.get("/api/data/qc/cells").status_code == 404
    run(c, "qc")
    r = c.get("/api/data/qc/cells", headers={"Accept-Encoding": "gzip"})
    assert r.status_code == 200 and r.headers["content-type"] == "application/x-cellstudio-columns"
    assert r.headers["content-encoding"] == "gzip"
    header, cols = decode_columns(r.content)
    assert [m["name"] for m in header["columns"]] == ["total_counts", "n_genes", "pct_mt", "complexity", "pass_qc"]
    assert header["n"] == 20 and cols["total_counts"][3] == 1003
    assert cols["pass_qc"].tolist()[:6] == [0, 1, 1, 1, 1, 0]
    assert abs(cols["complexity"][0] - np.log10(500) / np.log10(1000)) < 1e-5
    raw = c.get("/api/data/qc/cells", headers={"Accept-Encoding": "identity"})
    assert "content-encoding" not in raw.headers and raw.content == r.content
    assert c.get("/api/data/qc/nope").status_code == 404
    assert c.get("/api/data/zzz/decisions").status_code == 404


def test_data_doublets(make_client, tmp_path):
    c, _ = make_client()
    out = tmp_path / "out"
    out.mkdir()
    assert c.get("/api/data/doublets/scores").status_code == 404
    (out / "03_doublets.doublet_scores.tsv").write_text(
        "barcode\tdoublet_score\tpredicted_doublet\nA\t0.1\tfalse\nB\t0.9\ttrue\nC\t0.2\tfalse\n")
    (out / "03_doublets.doublet_hist.tsv").write_text(
        "# threshold=0.45\nbin_lo\tbin_hi\tn_observed\tn_simulated\n0.00\t0.05\t10\t2\n0.05\t0.10\t7\t3\n")
    _, cols = decode_columns(c.get("/api/data/doublets/scores").content)
    assert np.allclose(cols["score"], [0.1, 0.9, 0.2]) and cols["predicted"].tolist() == [0, 1, 0]
    h = c.get("/api/data/doublets/hist").json()
    assert h["threshold"] == 0.45 and h["bins"][1] == dict(lo=0.05, hi=0.1, observed=7, simulated=3)


def test_data_umap_embedding(make_client, tmp_path):
    zarr = pytest.importorskip("zarr")
    c, _ = make_client()
    assert c.get("/api/data/umap/embedding").status_code == 404
    store = tmp_path / "out" / "04_umap.zarr"  # the layout; the labels come from the cluster store
    g = zarr.open_group(str(store), mode="w")
    xy = np.arange(12, dtype=np.float32).reshape(6, 2)
    g.create_group("obsm").create_array("X_umap", data=xy)
    labels = zarr.open_group(str(tmp_path / "out" / "05_cluster.zarr"), mode="w").create_group("obs")
    labels.create_array("leiden", data=np.array(["10", "2", "2", "0", "10", "0"], dtype=str))
    obs = g.create_group("obs")
    obs.create_array("total_counts", data=np.arange(6, dtype=np.float64))
    obs.create_array("n_genes_by_counts", data=np.arange(6, dtype=np.float64) * 2)
    obs.create_array("pct_counts_mt", data=np.arange(6, dtype=np.float64) / 10)
    r = c.get("/api/data/umap/embedding")
    assert r.status_code == 200
    header, cols = decode_columns(r.content)
    assert [m["name"] for m in header["columns"]] == ["x", "y", "cluster", "total_counts", "n_genes", "pct_mt"]
    assert header["columns"][2]["categories"] == ["0", "2", "10"]
    assert cols["x"].tolist() == xy[:, 0].tolist() and cols["cluster"].tolist() == [2, 1, 1, 0, 2, 0]
    assert cols["n_genes"].tolist() == [0, 2, 4, 6, 8, 10]


def test_atac_qc_metrics_and_rna_only_views_refused(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    wf = make_workflow(str(tmp_path / "frag.tsv.gz"), str(out), modality="atac")
    c = TestClient(create_app(wf, runner=JobRunner(env=dict(os.environ))))
    s = c.get("/api/schema").json()
    assert s["modality"] == "atac" and set(s["titles"]) == set(s["blurbs"]) == set(s["phases"])
    assert s["titles"]["qc"] == "QC" and "features" in s["phases"]
    (out / "02_qc.tsv").write_text("barcode\tn_fragments\tnucleosome_ratio\tFRiP\tpass_qc\n"
                                   "A\t1500\t1.1\t0.4\ttrue\nB\t80\tNA\t\tfalse\n")
    header, cols = decode_columns(c.get("/api/data/qc/metrics").content)
    assert [m["name"] for m in header["columns"]] == ["n_fragments", "nucleosome_ratio", "FRiP", "pass_qc"]
    assert cols["n_fragments"].tolist() == [1500, 80] and cols["pass_qc"].tolist() == [1, 0]
    assert np.isnan(cols["nucleosome_ratio"][1]) and np.isnan(cols["FRiP"][1])
    for view in ("qc/cells", "qc/umap", "features/scree", "cluster/sweep", "markers/groups"):
        assert c.get(f"/api/data/{view}").status_code == 404


def test_umap_embedding_drops_cells_without_layout(make_client, tmp_path):
    zarr = pytest.importorskip("zarr")
    c, _ = make_client()
    g = zarr.open_group(str(tmp_path / "out" / "04_umap.zarr"), mode="w")
    xy = np.array([[0.0, 1.0], [np.nan, np.nan], [2.0, 3.0]], dtype=np.float32)
    g.create_group("obsm").create_array("X_umap", data=xy)
    g.create_group("obs").create_array("total_counts", data=np.arange(3, dtype=np.float64))
    header, cols = decode_columns(c.get("/api/data/umap/embedding").content)
    assert header["n"] == 2 and cols["x"].tolist() == [0.0, 2.0] and cols["total_counts"].tolist() == [0.0, 2.0]


def test_static_and_placeholder(make_client, tmp_path):
    c, wf = make_client()
    r = c.get("/")
    assert r.status_code == 200 and "cellStudio" in r.text
    static = tmp_path / "static"
    static.mkdir()
    (static / "index.html").write_text("<p>hello ui</p>")
    c2 = TestClient(create_app(wf, static_dir=static, autosave=False))
    assert "hello ui" in c2.get("/").text and c2.get("/api/workflow").status_code == 200


def test_docs_served_whitelisted(make_client, tmp_path):
    from cellTools.ui.server import docs
    c, _ = make_client()
    r = c.get("/docs/cellstudio/guide.md")
    assert r.status_code == 200 and r.headers["content-type"].startswith("text/markdown")
    assert r.content == (REPO / "docs/cellstudio/guide.md").read_bytes()
    assert c.get("/docs/README.md").content == (REPO / "README.md").read_bytes()
    assert c.get("/docs/doublet_tools.md").status_code == 200
    assert c.get("/docs/benchmarks/neighbors_k_auto.md").status_code == 200
    img = c.get("/docs/cellstudio/img/02-qc.png")
    assert img.status_code == 200 and img.headers["content-type"] == "image/png" and img.content[:4] == b"\x89PNG"
    assert c.get("/api/docs").status_code == 200   # the OpenAPI page moved here; /docs/ is the documentation
    # nothing else is served, and the URL never leaves the whitelist
    for bad in ("", "contract.md", "cellstudio", "cellstudio/", "cellstudio/notes.txt", "cellstudio/none.md",
                "tutorials/index.md", "benchmarks/markers_spike.rs", "cellstudio/img/none.png",
                "../pyproject.toml", "%2e%2e/pyproject.toml", "..%2fpyproject.toml", "cellstudio/../../pyproject.toml",
                "cellstudio/%2e%2e/%2e%2e/pyproject.toml", "cellstudio/img/..%2f..%2fguide.md",
                "cellstudio%2f..%2f..%2fpyproject.toml", "/etc/passwd", "%2fetc%2fpasswd", "cellstudio/guide.md%00",
                "cellstudio/guide.md/", "cellstudio\\guide.md", "README.md/../setup.py", "setup.py", "src/cellTools/__init__.py"):
        r = c.get(f"/docs/{bad}")
        assert r.status_code == 404, (bad, r.status_code)
    # a symlink inside the whitelisted names may not lead out of the root
    root = tmp_path / "root"
    (root / "docs" / "benchmarks").mkdir(parents=True)
    (root / "docs" / "cellstudio").mkdir()
    (tmp_path / "secret.md").write_text("secret")
    (root / "docs" / "benchmarks" / "evil.md").symlink_to(tmp_path / "secret.md")
    (root / "docs" / "cellstudio" / "ok.md").write_text("fine")
    (root / "README.md").write_text("readme")
    assert docs.read("benchmarks/evil.md", root) is None
    assert docs.read("cellstudio/ok.md", root) == (b"fine", "text/markdown; charset=utf-8")
    assert docs.read("README.md", root)[0] == b"readme"


# ---- the real tools ----------------------------------------------------------------------------
def _real_setup():
    h5 = next((p for p in (REPO / H5_REL, Path.home() / "bioinfo/scdeeptools" / H5_REL) if p.is_file()), None)
    if h5 is None:
        pytest.skip("martzloff h5 not available")
    env = tool_env()
    if "CELLTOOLS_BIN_DIR" not in env:
        for d in (REPO / "rust/target/release", Path.home() / "bioinfo/scdeeptools/rust/target/release"):
            if (d / "cellQC-rna-rs").is_file():
                env["CELLTOOLS_BIN_DIR"] = str(d)
                break
    if shutil.which("cellQC-rna", path=env["PATH"]) is None:
        pytest.skip("cellQC-rna console script not installed")
    if "CELLTOOLS_BIN_DIR" not in env and shutil.which("cellQC-rna-rs", path=env["PATH"]) is None:
        pytest.skip("Rust binaries not built")
    return h5, env


def test_end_to_end_real_tools(tmp_path):
    h5, env = _real_setup()
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
    wf.settings.threads = 2
    c = TestClient(create_app(wf, runner=JobRunner(env=env)))
    assert c.put("/api/workflow/params", json=dict(phase="qc", values=dict(mt_prefix="mt-"))).status_code == 200
    for phase in ("qc", "features", "graph", "cluster"):
        info = run(c, phase, 900)
        assert info["state"] == "done", (phase, c.get(f"/api/jobs/{info['id']}").json())
        if phase != "cluster":
            assert c.post(f"/api/phases/{phase}/lock").status_code == 200, phase
    st = c.get("/api/workflow").json()
    assert all(st["is_current"][p] for p in ("qc", "features", "graph", "cluster"))
    assert (tmp_path / "out" / "workflow.yaml").is_file()
    header, cols = decode_columns(c.get("/api/data/qc/cells").content)
    assert header["n"] == 7022 and 0 < cols["pass_qc"].sum() < 7022
    assert c.get("/api/data/umap/embedding").status_code == 404  # not computed yet
    pytest.importorskip("umap")
    c.put("/api/workflow/params", json={"phase": "umap", "values": {"n_neighbors": 12}})
    info = run(c, "umap", 900)
    assert info["state"] == "done", (info, c.get(f"/api/jobs/{info['id']}").json())
    assert (tmp_path / "out" / "04_umap.zarr").is_dir() and not (tmp_path / "out" / "04_umap.zarr" / "04_graph.zarr").exists()
    header, cols = decode_columns(c.get("/api/data/umap/embedding").content)
    assert {"x", "y", "cluster"} <= set(cols) and len(cols["x"]) == header["n"] > 5000
    assert c.get("/api/workflow").json()["is_current"]["umap"]


# ---- shared-secret proxy check (CELLSTUDIO_PROXY_TOKEN) ------------------------------------------

TOKEN = "s3cr3t-proxy-token"
GUARDED = [("GET", "/api/workflow"), ("GET", "/api/schema"), ("POST", "/api/phases/qc/run"),
           ("GET", "/"), ("GET", "/api/docs"), ("GET", "/docs/README.md"), ("GET", "/api/jobs/x/events")]


def test_proxy_token_rejects_missing_and_wrong_header(make_client, monkeypatch):
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", TOKEN)
    c, _ = make_client()
    for headers in ({}, {"X-Proxy-Token": "wrong"}, {"X-Proxy-Token": TOKEN + "x"}, {"X-Proxy-Token": ""}):
        for method, path in GUARDED:
            r = c.request(method, path, headers=headers)
            assert r.status_code == 401 and r.json() == {"detail": "unauthorized"}, (method, path, headers)
            assert TOKEN not in r.text and TOKEN not in str(r.headers)
    # the rejected POST started nothing
    assert c.get("/api/workflow", headers={"X-Proxy-Token": TOKEN}).json()["running_job"] is None


def test_proxy_token_right_header_reaches_the_app_and_sse(make_client, monkeypatch):
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", TOKEN)
    c, _ = make_client()
    c.headers["X-Proxy-Token"] = TOKEN
    assert c.get("/api/schema").status_code == 200
    assert c.get("/api/docs").status_code == 200
    assert c.get("/docs/README.md").status_code == 200  # the served documentation sits behind the token too
    job = c.post("/api/phases/qc/run").json()
    with c.stream("GET", f"/api/jobs/{job['id']}/events") as r:
        assert r.status_code == 200 and r.headers["content-type"].startswith("text/event-stream")
        events = [json.loads(x[6:]) for x in r.iter_lines() if x.startswith("data: ")]
    assert events[-1] == {"type": "state", "state": "done"}
    del c.headers["X-Proxy-Token"]
    with c.stream("GET", f"/api/jobs/{job['id']}/events") as r:
        assert r.status_code == 401


def test_proxy_token_guards_static_files_and_dev_events(tmp_path, monkeypatch):
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", TOKEN)
    static = tmp_path / "static"
    static.mkdir()
    (static / "index.html").write_text("<html><body>hi</body></html>")
    (static / "app.js").write_text("x=1")
    c = TestClient(create_app(Workflow(), static_dir=static, autosave=False, dev=True))
    for path in ("/", "/app.js", "/api/dev/events", "/api/openapi.json"):
        assert c.get(path).status_code == 401, path
    assert c.get("/app.js", headers={"X-Proxy-Token": TOKEN}).text == "x=1"


def test_proxy_token_unset_or_empty_changes_nothing(make_client, monkeypatch):
    monkeypatch.delenv("CELLSTUDIO_PROXY_TOKEN", raising=False)
    c, _ = make_client()
    assert c.get("/api/schema").status_code == 200
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", "")
    c, _ = make_client()
    assert c.get("/api/schema").status_code == 200


def test_tools_do_not_inherit_the_proxy_token(monkeypatch):
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", TOKEN)
    assert "CELLSTUDIO_PROXY_TOKEN" not in tool_env()


# ---- result cache ------------------------------------------------------------------------------
def _starts(log):
    return log.read_text().split() if log.exists() else []


def _set(c, phase, **values):
    assert c.put("/api/workflow/params", json=dict(phase=phase, values=values)).status_code == 200


def _files(root):
    return {str(p.relative_to(root)): p.read_bytes() for p in sorted(Path(root).rglob("*")) if p.is_file()}


def _outputs(out, stem):
    """name -> contents of the store and sidecars of a phase, whether they are links or plain files."""
    return {p.name: (_files(p) if p.is_dir() else p.read_bytes()) for p in sorted(out.glob(f"{stem}*"))}


def test_cache_second_run_and_change_and_revert_start_no_process(make_client, tmp_path):
    log, out = tmp_path / "starts.txt", tmp_path / "out"
    c, _ = make_client(STUB_COUNT=str(log))
    _set(c, "cluster", resolution=0.4)
    for phase in ("qc", "features", "graph", "cluster"):
        assert run(c, phase)["state"] == "done"
    assert _starts(log) == ["cellQC-rna", "cellRNA", "cellNeighbors", "cellCluster"]
    first = _outputs(out, "05_cluster")
    assert (out / "05_cluster.zarr").is_symlink() and "05_cluster.cellCluster.decisions.json" in first
    assert c.get("/api/workflow").json()["cache"]["hit"]["cluster"] is True  # a rerun would be a hit

    assert run(c, "cluster")["state"] == "done"  # identical parameters
    assert len(_starts(log)) == 4
    assert "cache hit" in (out / "logs" / "cluster.log").read_text()

    _set(c, "cluster", resolution=0.8)
    assert c.get("/api/workflow").json()["cache"]["hit"]["cluster"] is False
    assert run(c, "cluster")["state"] == "done"
    assert _starts(log)[4:] == ["cellCluster"]

    _set(c, "cluster", resolution=0.4)  # back to the first value
    assert c.get("/api/workflow").json()["cache"]["hit"]["cluster"] is True
    assert run(c, "cluster")["state"] == "done"
    assert len(_starts(log)) == 5
    assert _outputs(out, "05_cluster") == first  # what a recomputation produced
    st = c.get("/api/workflow").json()
    assert st["is_current"]["cluster"] and st["runs"]["cluster"]["resolved"] == {"resolution": 0.4}
    assert st["status"]["cluster"] == "open"


def test_cache_upstream_change_misses_downstream_and_reverts_upstream(make_client, tmp_path):
    log = tmp_path / "starts.txt"
    c, _ = make_client(STUB_COUNT=str(log))
    for phase in ("qc", "features", "graph", "cluster"):
        run(c, phase)
    _set(c, "graph", n_neighbors=30)
    assert run(c, "graph")["state"] == "done" and len(_starts(log)) == 5
    assert c.get("/api/workflow").json()["cache"]["hit"]["cluster"] is False  # built on another graph
    run(c, "cluster")
    assert len(_starts(log)) == 6
    _set(c, "graph", n_neighbors=15)
    assert run(c, "graph")["state"] == "done"
    _set(c, "graph", n_neighbors=30)
    run(c, "graph")
    run(c, "cluster")
    # 15 is the default, already computed in the first chain, so going back to 15 and again to 30 starts nothing
    assert len(_starts(log)) == 6


def test_cache_never_serves_a_damaged_entry(make_client, tmp_path):
    log, out = tmp_path / "starts.txt", tmp_path / "out"
    c, _ = make_client(STUB_COUNT=str(log))
    _set(c, "cluster", resolution=0.4)
    for phase in ("qc", "features", "graph", "cluster"):
        run(c, phase)
    entry = (out / "05_cluster.zarr").resolve().parent
    _set(c, "cluster", resolution=0.8)
    run(c, "cluster")
    (entry / "05_cluster.zarr" / "zarr.json").unlink()  # a killed job's leftovers, a deleted file
    _set(c, "cluster", resolution=0.4)
    run(c, "cluster")
    assert len(_starts(log)) == 6  # recomputed, not served
    assert (out / "05_cluster.zarr" / "zarr.json").is_file()
    assert not list((out / "cache").glob(".tmp-*"))


def test_cache_explore_and_clear(make_client, tmp_path):
    log, out = tmp_path / "starts.txt", tmp_path / "out"
    c, _ = make_client(STUB_COUNT=str(log))
    for phase in ("qc", "features", "graph"):
        run(c, phase)
    wait_job(c, c.post("/api/phases/cluster/explore").json())
    assert len(_starts(log)) == 4
    wait_job(c, c.post("/api/phases/cluster/explore").json())
    assert len(_starts(log)) == 4 and c.get("/api/data/cluster/sweep").json()[0]["clusters"] == 3
    cache = c.get("/api/workflow").json()["cache"]
    assert cache["entries"] == 4 and cache["bytes"] > 0 and cache["hit"]["explore"] is True

    r = c.post("/api/cache/clear")
    assert r.status_code == 200 and r.json()["cache"]["entries"] == 0 and r.json()["cache"]["bytes"] == 0
    assert not (out / "04_graph.zarr").is_symlink() and (out / "04_graph.zarr" / "zarr.json").is_file()
    assert c.get("/api/data/cluster/sweep").json()[0]["clusters"] == 3  # results shown are kept as plain files
    assert run(c, "graph")["state"] == "done" and _starts(log)[-1] == "cellNeighbors"  # nothing left to reuse


def test_cache_off_runs_every_time(make_client, tmp_path):
    log = tmp_path / "starts.txt"
    c, _ = make_client(cache_size_gb=0, STUB_COUNT=str(log))
    run(c, "qc")
    run(c, "qc")
    assert _starts(log) == ["cellQC-rna", "cellQC-rna"]
    assert not (tmp_path / "out" / "01_qc.zarr").is_symlink() and not (tmp_path / "out" / "cache").exists()


def test_cache_real_tools_hit_equals_recomputation(tmp_path):
    """Run, change a parameter, change it back: the stores of the cache hit are those of a recomputation."""
    pytest.importorskip("umap")
    h5, env = _real_setup()

    def make(name, **kw):
        wf = Workflow()
        wf.settings.input, wf.settings.outdir, wf.settings.threads = str(h5), str(tmp_path / name), 2
        c = TestClient(create_app(wf, runner=JobRunner(env=env), **kw))
        _set(c, "qc", mt_prefix="mt-")
        _set(c, "cluster", resolution=0.4)
        return c

    def chain(c, phases=("qc", "features", "graph", "cluster", "umap")):
        for phase in phases:
            info = run(c, phase, 900)
            assert info["state"] == "done", (phase, c.get(f"/api/jobs/{info['id']}").json())

    def stores(name):  # the stores, not the sidecars: those name the output directory
        out = tmp_path / name
        return {p.name: _files(p) for p in sorted(out.glob("0*.zarr"))}

    c = make("cached")
    chain(c)
    first = stores("cached")
    assert (tmp_path / "cached" / "05_cluster.zarr").is_symlink()

    _set(c, "cluster", resolution=0.8)
    chain(c, ["cluster"])
    assert stores("cached")["05_cluster.zarr"] != first["05_cluster.zarr"]
    _set(c, "cluster", resolution=0.4)
    assert c.get("/api/workflow").json()["cache"]["hit"]["cluster"] is True
    t0 = time.monotonic()
    chain(c, ["cluster"])
    hit_s = time.monotonic() - t0
    print(f"cache hit of the cluster phase: {hit_s:.2f} s (shared, heavily loaded machine)")
    assert "cache hit" in (tmp_path / "cached" / "logs" / "cluster.log").read_text()
    assert stores("cached") == first

    _set(c, "graph", n_neighbors=25)  # a new graph, then back: graph and cluster come from the cache
    chain(c, ["graph", "cluster"])
    _set(c, "graph", n_neighbors=15)
    chain(c, ["graph", "cluster"])
    assert stores("cached") == first

    fresh = make("fresh", cache_size_gb=0)  # the same chain computed from scratch, no cache
    chain(fresh)
    assert stores("fresh") == first
    assert c.get("/api/workflow").json()["runs"]["cluster"]["resolved"] == \
        fresh.get("/api/workflow").json()["runs"]["cluster"]["resolved"]


def test_real_qc_view_all_cells_on_martzloff(tmp_path):
    h5, env = _real_setup()
    pytest.importorskip("umap")
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
    wf.settings.threads = 2
    c = TestClient(create_app(wf, runner=JobRunner(env=env)))
    assert c.put("/api/workflow/params", json=dict(phase="qc", values=dict(mt_prefix="mt-"))).status_code == 200
    assert run(c, "qc")["state"] == "done"
    # cellQC-rna + cellRNA + a cold umap-learn process: about a minute, several on a loaded machine
    info = wait_job(c, c.post("/api/phases/qc/explore").json(), timeout=900)
    assert info["state"] == "done", (info, c.get(f"/api/jobs/{info['id']}").json())
    header, cells = decode_columns(c.get("/api/data/qc/cells").content)
    umap = c.get("/api/data/qc/umap")
    assert umap.status_code == 200, umap.json()  # a stale cellQC-rna without decisions.json lands here
    header, cols = decode_columns(umap.content)
    assert header["n"] == 7022 and {"x", "y", "removed_by"} <= set(cols)
    # the server colours the layout by the applied thresholds: it agrees with pass_qc cell for cell
    assert int((cols["removed_by"] == 0).sum()) == int(cells["pass_qc"].sum())
    assert 0 < (cols["removed_by"] != 0).sum() < 7022 and np.isfinite(cols["x"]).all()
    assert c.get("/api/workflow").json()["qc_view"]["current"] is True


# ---- build id and user activity (card #90: deploy only when idle) ---------------------------------

def test_build_id_order_env_then_file_then_git(tmp_path, monkeypatch):
    from cellTools.ui.server import build
    build.build_id.cache_clear()
    monkeypatch.setenv("CELLSTUDIO_BUILD", "abc123")
    assert build.build_id() == "abc123"
    build.build_id.cache_clear()
    monkeypatch.delenv("CELLSTUDIO_BUILD")
    f = tmp_path / "BUILD"
    f.write_text("deadbeef\n")
    monkeypatch.setattr(build, "BUILD_FILE", f)
    assert build.build_id() == "deadbeef"
    build.build_id.cache_clear()
    monkeypatch.setattr(build, "BUILD_FILE", tmp_path / "missing")
    assert build.build_id() not in ("", "abc123", "deadbeef")  # git describe of this checkout, or "unknown"
    build.build_id.cache_clear()


def test_activity_counts_user_requests_not_polling(make_client, monkeypatch):
    from cellTools.ui.server import build
    monkeypatch.setenv("CELLSTUDIO_BUILD", "abc123")
    build.build_id.cache_clear()
    c, _ = make_client()
    a = c.get("/api/activity").json()
    assert a["build"] == "abc123" and c.get("/api/session").json()["build"] == "abc123"
    assert (a["jobs_running"], a["active_sessions"], a["stalled_sessions"], a["last_activity"]) == (0, 0, 0, None)
    for path in ("/api/workflow", "/api/schema", "/api/activity", "/api/session"):  # polling: not activity
        c.get(path)
    assert c.get("/api/activity").json()["active_sessions"] == 0
    r = c.get("/")                                                        # a page load is
    assert build.COOKIE in r.cookies
    c.put("/api/workflow/params", json=dict(phase="qc", values={}))      # and so is a write, same browser
    a = c.get("/api/activity").json()
    assert a["active_sessions"] == 1 and a["last_activity"] is not None
    other = TestClient(c.app)
    other.get("/")
    assert c.get("/api/activity").json()["active_sessions"] == 2
    clock = [0.0]
    c.app.state.activity.clock = lambda: clock[0]
    c.app.state.activity.seen = {"a": 0.0, "b": -build.STALL_SECONDS - 1, "c": -build.FORGET_SECONDS - 1}
    a = c.get("/api/activity").json()
    assert (a["active_sessions"], a["stalled_sessions"]) == (1, 1)
    build.build_id.cache_clear()


def test_activity_reports_a_running_job(make_client):
    c, _ = make_client(STUB_MODE="sleep")
    job = c.post("/api/phases/qc/run").json()
    assert c.get("/api/activity").json()["jobs_running"] == 1
    c.post(f"/api/jobs/{job['id']}/cancel")
    wait_job(c, job)
    assert c.get("/api/activity").json()["jobs_running"] == 0


def test_activity_answers_before_a_session_and_behind_the_token(tmp_path, monkeypatch):
    c = TestClient(create_app(None, outdir=tmp_path / "o"))
    assert c.get("/api/activity").status_code == 200
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", TOKEN)
    c = TestClient(create_app(None, outdir=tmp_path / "o"))
    assert c.get("/api/activity").status_code == 401
    assert c.get("/api/activity", headers={"X-Proxy-Token": TOKEN}).status_code == 200
