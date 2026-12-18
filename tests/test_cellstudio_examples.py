"""cellStudio example datasets: the resumable download and the catalog endpoints."""
import http.server
import threading
import time

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")
pytest.importorskip("pydantic")
pytest.importorskip("yaml")
pytest.importorskip("numpy")
pytest.importorskip("h5py")
pytest.importorskip("zarr")

from fastapi.testclient import TestClient  # noqa: E402

from cellTools.ui.server import create_app, examples  # noqa: E402

BODIES = {"/a.h5ad": b"h" * 300_000, "/f.gz": bytes(range(256)) * 2000, "/f.tbi": b"t" * 1000}


class Handler(http.server.BaseHTTPRequestHandler):
    """Serves BODIES with Range support; ``cut`` limits how many bytes one response sends."""
    cut = None

    def do_GET(self):
        body, start = BODIES[self.path], 0
        if "Range" in self.headers:
            start = int(self.headers["Range"].split("=")[1].rstrip("-"))
        self.send_response(206 if start else 200)
        self.send_header("Content-Length", str(len(body) - start if self.cut is None else min(self.cut, len(body) - start)))
        self.end_headers()
        self.wfile.write(body[start:] if self.cut is None else body[start:start + self.cut])

    def log_message(self, *a):
        pass


@pytest.fixture
def server():
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    Handler.cut = None
    yield f"http://127.0.0.1:{srv.server_port}"
    srv.shutdown()


def entry(base):
    files = {k: dict(url=base + p, bytes=len(BODIES[p])) for k, p in
             (("H5AD", "/a.h5ad"), ("ATAC_FRAGMENT", "/f.gz"), ("ATAC_INDEX", "/f.tbi"))}
    return dict(id="ds1", collection_id="c", title="T", collection="C", doi=None, organism=["Homo sapiens"],
                tissue=["kidney"], disease=["normal"], assay=["10x multiome"], cell_count=5, files=files)


def test_interrupted_download_resumes_and_matches_the_source(server, tmp_path):
    e = entry(server)
    Handler.cut = 1000  # every response stops short: the size check must catch it
    with pytest.raises(OSError, match="expected"):
        examples.download(tmp_path, e)
    assert (tmp_path / "examples/ds1/rna.h5ad.part").stat().st_size == 1000
    Handler.cut = None
    d = examples.download(tmp_path, e)
    assert (d / "rna.h5ad").read_bytes() == BODIES["/a.h5ad"]
    assert (d / "fragments.tsv.gz").read_bytes() == BODIES["/f.gz"]
    assert list(d.glob("*.part")) == []


def test_catalog_lists_only_complete_multiome_entries():
    cat = examples.catalog()
    assert cat
    for e in cat:
        assert set(e["files"]) == set(examples.ASSETS)
        assert any("multiome" in a for a in e["assay"])


def test_download_endpoint_reports_progress_to_ready_and_unknown_is_404(server, tmp_path, monkeypatch):
    e = entry(server)
    monkeypatch.setattr(examples, "catalog", lambda: [e])
    c = TestClient(create_app(None, outdir=tmp_path))
    listed = c.get("/api/examples").json()  # works before a modality is chosen
    assert [(x["id"], x["state"], x["done_bytes"]) for x in listed] == [("ds1", "idle", 0)]
    assert c.post("/api/examples/nope/download").status_code == 404
    assert c.post("/api/examples/ds1/download").status_code == 200
    for _ in range(100):
        now = c.get("/api/examples").json()[0]
        if now["state"] != "downloading":
            break
        time.sleep(0.05)
    assert now["state"] == "ready" and now["done_bytes"] == now["total_bytes"]
    assert (tmp_path / "examples/ds1/rna.h5ad").is_file()
