"""cellStudio --sessions: one analysis per browser cookie, a shared cache, one job queue, 30-day expiry."""
import json
import os
import time
from pathlib import Path

import pytest

pytest.importorskip("pydantic")
pytest.importorskip("yaml")
pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from fastapi.testclient import TestClient  # noqa: E402

from cellTools.ui.server import cache, create_app  # noqa: E402
from cellTools.ui.server.build import COOKIE  # noqa: E402
from cellTools.ui.server.jobs import JobRunner, Step  # noqa: E402
from cellTools.ui.server.sessions import Registry  # noqa: E402

from test_cellstudio_server import run, stub_bin, wait_job  # noqa: E402,F401


@pytest.fixture
def shared(tmp_path, stub_bin):  # noqa: F811
    """A --sessions app and a function making one browser (a TestClient with its own cookie jar)."""
    h5 = tmp_path / "in.h5"
    h5.write_bytes(b"not really an h5 file")
    home = tmp_path / "home"
    env = dict(os.environ, PATH=f"{stub_bin}{os.pathsep}{os.environ['PATH']}")
    app = create_app(None, outdir=home, runner=JobRunner(env=env), sessions=True, default_input=str(h5))

    def browser():
        c = TestClient(app)
        assert c.get("/").status_code in (200, 404)  # the page sets the cookie
        assert c.cookies.get(COOKIE)
        return c
    return app, browser, home, h5


def test_each_browser_has_its_own_workflow(shared):
    app, browser, home, _ = shared
    a, b = browser(), browser()
    assert a.cookies[COOKIE] != b.cookies[COOKIE]
    assert a.put("/api/workflow/params", json=dict(phase="qc", values=dict(min_genes=300))).status_code == 200
    assert a.get("/api/workflow").json()["parameters"]["qc"]["min_genes"] == 300
    assert b.get("/api/workflow").json()["parameters"]["qc"]["min_genes"] != 300
    sa = a.get("/api/session").json()
    assert sa["shared"] is True and sa["outdir"].startswith(str(home / "sessions" / a.cookies[COOKIE]))
    assert (Path(sa["outdir"]) / "workflow.yaml").is_file()


def test_cookie_is_secure_behind_https_only(shared):
    app, *_ = shared
    plain = TestClient(app).get("/").headers["set-cookie"]
    assert "HttpOnly" in plain and "Max-Age=2592000" in plain and "Secure" not in plain
    proxied = TestClient(app).get("/", headers={"X-Forwarded-Proto": "https"}).headers["set-cookie"]
    assert "Secure" in proxied


def test_bad_cookie_gets_a_new_id(shared):
    app, *_ = shared
    r = TestClient(app).get("/api/session", headers={"Cookie": f"{COOKIE}=../../etc"})
    assert r.status_code == 200 and r.cookies[COOKIE] != "../../etc"
    assert not (app.state.registry.root / "etc").exists()


def test_session_comes_back_from_disk(shared):
    app, browser, home, _ = shared
    a = browser()
    a.put("/api/workflow/params", json=dict(phase="qc", values=dict(min_genes=321)))
    sid = a.cookies[COOKIE]
    reg = app.state.registry
    reg.sessions.clear()  # what the idle-hour drop does
    assert a.get("/api/workflow").json()["parameters"]["qc"]["min_genes"] == 321
    assert json.loads((home / "sessions" / sid / "current.json").read_text())["modality"] == "rna"


def test_cache_is_shared_between_browsers(shared):
    app, browser, home, _ = shared
    a, b = browser(), browser()
    assert run(a, "qc")["state"] == "done"
    st = b.get("/api/workflow").json()
    assert st["cache"]["hit"]["qc"] is True and st["cache"]["shared"] is True
    log = [ln for ln in wait_job(b, b.post("/api/phases/qc/run").json()).get("lines", [])]
    assert b.get("/api/phases/qc/log").text.count("cache hit") == 1, log
    assert (home / "cache").is_dir() and len(cache.entries(home)) == 1
    assert b.post("/api/cache/clear").status_code == 409


def test_job_queue_one_at_a_time_with_positions(shared):
    app, browser, *_ = shared
    runner = app.state.registry.runner
    a, b = browser(), browser()
    ja = runner.submit("test", None, [Step(["sleep", "1"], None)], owner=a.cookies[COOKIE])
    t0 = time.time()
    while ja.state != "running" and time.time() - t0 < 10:
        time.sleep(0.02)
    jb = runner.submit("test", None, [Step(["true"], None)], owner=b.cookies[COOKIE])
    assert ja.state == "running" and jb.state == "queued" and jb.info()["position"] == 1
    assert b.get(f"/api/jobs/{jb.id}").json()["position"] == 1
    assert a.get(f"/api/jobs/{jb.id}").status_code == 404  # another browser's job
    assert b.post("/api/phases/qc/run").status_code == 409  # one job per browser
    assert any(e.get("type") == "position" for e in jb.events)
    for j in (ja, jb):
        t0 = time.time()
        while j.state not in ("done", "failed", "cancelled") and time.time() - t0 < 10:
            time.sleep(0.05)
    assert ja.state == jb.state == "done" and jb.started >= ja.finished


def test_cancel_while_queued_never_starts(shared):
    app, browser, *_ = shared
    runner = app.state.registry.runner
    a, b, c = browser(), browser(), browser()
    ja = runner.submit("test", None, [Step(["sleep", "2"], None)], owner=a.cookies[COOKIE])
    t0 = time.time()
    while ja.state != "running" and time.time() - t0 < 10:  # the worker has taken it off the queue
        time.sleep(0.02)
    jb = runner.submit("test", None, [Step(["true"], None)], owner=b.cookies[COOKIE])
    jc = runner.submit("test", None, [Step(["true"], None)], owner=c.cookies[COOKIE])
    assert jc.position == 2
    assert b.post(f"/api/jobs/{jb.id}/cancel").json()["state"] == "cancelled"
    assert jc.position == 1
    t0 = time.time()
    while jc.state != "done" and time.time() - t0 < 10:
        time.sleep(0.05)
    assert jc.state == "done" and jb.started is None


def test_switch_dataset_keeps_the_old_folder(shared, tmp_path):
    app, browser, home, h5 = shared
    a = browser()
    a.put("/api/workflow/params", json=dict(phase="qc", values=dict(min_genes=222)))
    first = Path(a.get("/api/session").json()["outdir"])
    other = tmp_path / "other.h5"
    other.write_bytes(b"another file")
    r = a.post("/api/session", json=dict(modality="rna", input=str(other)))
    assert r.status_code == 200, r.text
    second = Path(r.json()["outdir"])
    assert second != first and second.parent == first.parent
    assert (first / "workflow.yaml").is_file() and (second / "workflow.yaml").is_file()
    # back to the first: its folder and workflow are picked up again
    assert a.get("/api/workflow").json()["parameters"]["qc"]["min_genes"] != 222
    back = a.post("/api/session", json=dict(modality="rna", input=str(h5))).json()
    assert Path(back["outdir"]) == first and back["workflow"]["parameters"]["qc"]["min_genes"] == 222


def test_load_refuses_outdir_and_uses_the_dataset_folder(shared):
    app, browser, *_ = shared
    a = browser()
    text = a.get("/api/workflow/save").text
    assert a.post("/api/workflow/load", json=dict(content=text, format="yaml", outdir="/tmp/x")).status_code == 422
    r = a.post("/api/workflow/load", json=dict(content=text, format="yaml"))
    assert r.status_code == 200, r.text
    assert r.json()["settings"]["outdir"] == a.get("/api/session").json()["outdir"]


def test_sweep_expires_old_sessions_then_their_cache(tmp_path, stub_bin):  # noqa: F811
    h5 = tmp_path / "in.h5"
    h5.write_bytes(b"x")
    home = tmp_path / "home"
    now = [1_000_000.0]
    env = dict(os.environ, PATH=f"{stub_bin}{os.pathsep}{os.environ['PATH']}")
    reg = Registry(home, runner=JobRunner(env=env), default_input=str(h5), clock=lambda: now[0])
    from cellTools.ui.server import core
    s = reg.get("a" * 22)
    core.set_params(s, "qc", dict(min_genes=250))
    job = core.run_phase(s, "qc")
    t0 = time.time()
    while job.state not in ("done", "failed") and time.time() - t0 < 30:
        time.sleep(0.05)
    assert job.state == "done" and len(cache.entries(home)) == 1
    reg.seen("a" * 22)
    os.utime(reg.dir("a" * 22) / "last_seen", (now[0], now[0]))
    assert reg.sweep()["expired"] == []  # fresh
    now[0] += 31 * 24 * 3600
    for e in cache.entries(home):  # the entry was last used long ago too
        os.utime(e / cache.MANIFEST, (now[0] - 31 * 24 * 3600,) * 2)
    out = reg.sweep()
    assert out["expired"] == ["a" * 22] and not reg.dir("a" * 22).exists()
    assert cache.entries(home) == [] and out["freed_bytes"] > 0


def test_unused_entry_of_a_live_session_is_kept_while_linked(tmp_path):
    home = tmp_path
    (home / "cache" / "e1").mkdir(parents=True)
    (home / "cache" / "e1" / cache.MANIFEST).write_text("{}")
    (home / "cache" / "e1" / "qc.zarr").mkdir()
    ds = home / "sessions" / ("b" * 22) / "0123456789abcdef"
    ds.mkdir(parents=True)
    (ds / "qc.zarr").symlink_to(os.path.relpath(home / "cache" / "e1" / "qc.zarr", ds))
    old = time.time() - 90 * 24 * 3600
    os.utime(home / "cache" / "e1" / cache.MANIFEST, (old, old))
    assert cache.evict(home, 10**12, max_age=30 * 24 * 3600) == 0 and (home / "cache" / "e1").is_dir()
    (ds / "qc.zarr").unlink()
    assert cache.evict(home, 10**12, max_age=30 * 24 * 3600) >= 0 and not (home / "cache" / "e1").exists()
