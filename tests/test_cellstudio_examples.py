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


def test_download_endpoint_goes_through_peaks_to_ready_and_unknown_is_404(server, tmp_path, monkeypatch):
    e = entry(server)
    monkeypatch.setattr(examples, "catalog", lambda: [e])

    def fake_prepare(outdir, entry, threads=None):  # peak calling needs macs3 and real fragments
        p = examples.paths(outdir, entry)
        (tmp_path / "examples/ds1/peaks").mkdir()
        for k in ("peaks", "chrom_sizes"):
            open(p[k], "w").close()

    monkeypatch.setattr(examples, "prepare", fake_prepare)
    c = TestClient(create_app(None, outdir=tmp_path))
    listed = c.get("/api/examples").json()  # works before a modality is chosen
    assert [(x["id"], x["state"], x["done_bytes"]) for x in listed] == [("ds1", "idle", 0)]
    assert c.post("/api/examples/nope/download").status_code == 404
    assert c.post("/api/examples/ds1/download").status_code == 200
    for _ in range(100):
        now = c.get("/api/examples").json()[0]
        if now["state"] not in ("downloading", "peaks"):
            break
        time.sleep(0.05)
    assert now["state"] == "ready" and now["done_bytes"] == now["total_bytes"]
    assert now["paths"]["peaks"] == str(tmp_path / "examples/ds1/peaks/union.bed")


def test_failed_peak_calling_is_reported_and_the_download_is_kept(server, tmp_path, monkeypatch):
    e = entry(server)
    monkeypatch.setattr(examples, "catalog", lambda: [e])

    def failing(outdir, entry, threads=None):
        raise OSError("macs3 is not on PATH")

    monkeypatch.setattr(examples, "prepare", failing)
    c = TestClient(create_app(None, outdir=tmp_path))
    c.post("/api/examples/ds1/download")
    for _ in range(100):
        now = c.get("/api/examples").json()[0]
        if now["state"] not in ("downloading", "peaks"):
            break
        time.sleep(0.05)
    assert now["state"] == "error" and "macs3" in now["error"]
    assert now["done_bytes"] == now["total_bytes"]  # the retry button says "Call peaks", not "Download"


def write_tbi(path, extents):
    import gzip
    import struct
    names = b"".join(c.encode() + b"\0" for c in extents)
    body = b"TBI\x01" + struct.pack("<8i", len(extents), 2, 1, 2, 3, 35, 0, len(names)) + names
    for slots in extents.values():  # one bin with two chunks, then the linear index
        body += struct.pack("<iii", 1, 4681, 2) + bytes(32) + struct.pack("<i", slots) + bytes(8 * slots)
    path.write_bytes(gzip.compress(body))


def test_tabix_extents_are_read_past_bins_and_pick_the_mouse_genome(tmp_path, monkeypatch):
    for genome, size in (("mm39_ucsc", 100_000_000), ("mm10_ucsc", 95_000_000)):
        (tmp_path / genome / "genome_fasta").mkdir(parents=True)
        (tmp_path / genome / "genome_fasta" / "genome.fa.fai").write_text(f"chr1\t{size}\t0\t60\t61\nchr2\t5000\t0\t60\t61\n")
    monkeypatch.setattr(examples, "ORGANISMS", tmp_path)
    write_tbi(tmp_path / "f.tbi", {"chr1": 6100, "chr2": 1})
    assert examples.tbi_extents(tmp_path / "f.tbi") == {"chr1": 6100 * 16384, "chr2": 16384}
    assert examples.tbi_contigs(tmp_path / "f.tbi") == ["chr1", "chr2"]
    assert examples.pick_genome("NCBITaxon:10090", tmp_path / "f.tbi") == "GRCm39"  # 99.9 Mb: too long for mm10
    write_tbi(tmp_path / "g.tbi", {"chr1": 5700, "chr2": 1})
    assert examples.pick_genome("NCBITaxon:10090", tmp_path / "g.tbi") == "GRCm39"  # fits both: first candidate
    write_tbi(tmp_path / "h.tbi", {"chr1": 7000})
    with pytest.raises(ValueError, match="fits"):
        examples.pick_genome("NCBITaxon:10090", tmp_path / "h.tbi")
    assert examples.pick_genome("GRCm38", tmp_path / "h.tbi") == "GRCm38"  # a stated genome is taken as is


def test_h5ad_without_reference_genome_gives_the_organism(tmp_path):
    import h5py
    with h5py.File(tmp_path / "a.h5ad", "w") as f:
        obs = f.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset("_index", data=["AAA-1"], dtype=h5py.string_dtype())
        obs.create_dataset("cell_type", data=["T cell"], dtype=h5py.string_dtype())
        f.create_group("uns").create_dataset("organism_ontology_term_id", data="NCBITaxon:10090", dtype=h5py.string_dtype())
    assert examples.read_obs(tmp_path / "a.h5ad")[2] == "NCBITaxon:10090"


def test_cell_type_labels_become_clusters_and_unlabelled_cells_are_dropped(tmp_path):
    import h5py

    def cat(g, name, cats, codes):
        c = g.create_group(name)
        c.create_dataset("categories", data=cats, dtype=h5py.string_dtype())
        c.create_dataset("codes", data=codes, dtype="int8")

    with h5py.File(tmp_path / "a.h5ad", "w") as f:
        obs = f.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset("_index", data=["AAA-1", "CCC-1", "GGG-1"], dtype=h5py.string_dtype())
        cat(obs, "cell_type", ["T cell", "kidney loop of Henle"], [0, -1, 1])
        cat(obs, "reference_genome", ["GRCh38"], [0, 0, 0])
    barcodes, labels, genome = examples.read_obs(tmp_path / "a.h5ad")
    assert genome == "GRCh38"
    assert examples.write_clusters(tmp_path / "c.tsv", barcodes, labels) == 2
    assert (tmp_path / "c.tsv").read_text() == "AAA-1\tT_cell\nGGG-1\tkidney_loop_of_Henle\n"


def test_blacklist_gets_the_chromosome_names_of_the_genome(tmp_path):
    (tmp_path / "bl.bed").write_text("1\t5\t9\t.\t0\t.\nchrX\t1\t2\nMT\t1\t2\n")
    out = examples.named_like(tmp_path / "bl.bed", tmp_path / "out.bed", {"chr1", "chrX"})
    assert out.read_text() == "chr1\t5\t9\t.\t0\t.\nchrX\t1\t2\n"
