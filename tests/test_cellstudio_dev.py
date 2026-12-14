"""cellStudio --dev: uncached static files, the reload script, the change events; nothing without --dev."""
import json
import threading
import time

import pytest

pytest.importorskip("pydantic")
pytest.importorskip("yaml")
pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from fastapi.testclient import TestClient  # noqa: E402

from cellTools.ui.server import app as app_mod  # noqa: E402
from cellTools.ui.server import cli, create_app  # noqa: E402
from cellTools.workflow import Workflow  # noqa: E402


@pytest.fixture
def static(tmp_path):
    d = tmp_path / "static"
    (d / "js").mkdir(parents=True)
    (d / "index.html").write_text("<html><body><p>hi</p></body></html>")
    (d / "js" / "a.js").write_text("1")
    return d


def make(static, tmp_path, dev):
    return create_app(Workflow(), static_dir=static, autosave=False, dev=dev)


def test_not_dev_has_nothing(static, tmp_path):
    c = TestClient(make(static, tmp_path, False))
    assert c.get("/api/dev/events").status_code == 404
    assert "dev-reload" not in c.get("/").text


def test_dev_index_script_and_no_cache(static, tmp_path):
    c = TestClient(make(static, tmp_path, True))
    r = c.get("/")
    assert "js/dev-reload.js" in r.text and "<p>hi</p>" in r.text
    assert r.headers["cache-control"] == "no-store"
    assert c.get("/js/a.js").headers["cache-control"] == "no-store"


def test_dev_events_on_touch(static, tmp_path, monkeypatch):
    monkeypatch.setattr(app_mod, "DEV_POLL", 0.05)
    c = TestClient(make(static, tmp_path, True))
    threading.Timer(0.4, lambda: (static / "js" / "a.js").write_text("22")).start()
    events = []
    with c.stream("GET", "/api/dev/events") as r:
        assert r.headers["content-type"].startswith("text/event-stream")
        assert r.headers["cache-control"] == "no-cache" and r.headers["x-accel-buffering"] == "no"
        t0 = time.time()
        for line in r.iter_lines():
            if line.startswith("data: "):
                events.append(json.loads(line[6:]))
                if events[-1]["type"] == "reload" or time.time() - t0 > 10:
                    break
    assert events[0]["type"] == "hello"
    assert events[-1] == dict(type="reload", files=["js/a.js"])


def test_python_files_and_flag(monkeypatch):
    assert any(p.endswith("cli.py") for p in cli.python_files())
    called = []
    monkeypatch.setattr(cli, "supervise", lambda argv: called.append(argv))
    cli.main(["--input", "x", "--outdir", "y", "--dev", "--no-browser"])
    assert called and "--dev" in called[0]
