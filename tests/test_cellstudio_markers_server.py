"""cellStudio markers phase: command line, run, the read endpoints and export, against a stub
``cellMarkers`` (STUB: writes the contract's files, computes nothing) and a hand-built cluster store."""
import csv
import functools
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

pytest.importorskip("pydantic")
pytest.importorskip("yaml")
pytest.importorskip("fastapi")
pytest.importorskip("httpx")
np = pytest.importorskip("numpy")
zarr = pytest.importorskip("zarr")
sparse = pytest.importorskip("scipy.sparse")
anndata = pytest.importorskip("anndata")
pd = pytest.importorskip("pandas")

from fastapi.testclient import TestClient  # noqa: E402

from cellTools.ui.server import create_app  # noqa: E402
from cellTools.ui.server.jobs import JobRunner  # noqa: E402
from cellTools.workflow import Workflow  # noqa: E402
from cellTools.workflow.commands import build  # noqa: E402
from cellTools.workflow.modalities.rna import PHASES, STORES, Contrast, Within  # noqa: E402

GENES = [("GeneA", "ENSG1"), ("GeneB", "ENSG2"), ("GeneC", "ENSG3"), ("GeneD", "ENSG4")]
HEADER = ["contrast", "group_a", "group_b", "gene", "gene_id", "n_a", "n_b", "pct_a", "pct_b", "mean_a",
          "mean_b", "log2fc", "z", "p", "p_adj", "tested", "p_adj_method"]

# STUB: a stand-in for cellMarkers. It reads --contrast and writes 06_markers.tsv/.csv and the
# decisions.json with the contract's keys; every value is fixed. It is not a Wilcoxon test.
MARKERS_STUB = f"""#!{sys.executable}
import csv, json, os, sys
from pathlib import Path
a = sys.argv[1:]
if os.environ.get("STUB_COUNT"):
    open(os.environ["STUB_COUNT"], "a").write("cellMarkers\\n")
out = Path(a[a.index("-o") + 1])
contrasts = []
for i, x in enumerate(a):
    if x == "--contrast":
        left, right = a[i + 1].split(":")
        contrasts.append(([*left.split(",")], right))
genes = {GENES!r}
rows = []
for ca, cb in contrasts:
    label = "+".join(ca) + " vs " + ("rest" if cb == "rest" else cb.replace(",", "+"))
    for k, (g, gid) in enumerate(genes):
        tested = k < 3
        rows.append([label, "+".join(ca), "rest" if cb == "rest" else cb.replace(",", "+"), g, gid,
                     "10", "20", "0.5", "0.2", "1.5", "0.4", "{{:.4f}}".format(1.0 + k), "2.0",
                     "0.001" if tested else "NA", "0.004" if tested else "NA",
                     "true" if tested else "false", "BH"])
with open(out, "w", newline="") as f:
    w = csv.writer(f, delimiter="\\t", lineterminator="\\n")
    w.writerow({HEADER!r})
    w.writerows(rows)
with open(out.with_suffix(".csv"), "w", newline="") as f:
    w = csv.writer(f, lineterminator="\\n")
    w.writerow({HEADER!r})
    w.writerows(rows)
name = out.name.removesuffix(".tsv")
decisions = {{"schema": 1, "tool": "cellMarkers", "phase": "markers", "resolved": {{}}, "rules": {{}},
             "counts": {{"contrasts": len(contrasts), "rows": len(rows)}}, "warnings": [],
             "diagnostics": {{"test": "wilcoxon", "tie_correct": True, "logfc_method": "seurat",
                             "p_adjust": "bh", "p_adjust_rule": "all genes in store", "p_caveat": None,
                             "genes_in_store": len(genes), "groupby": "leiden", "min_pct": 0.08,
                             "min_logfc": 0.25, "only_pos": True, "write_all": False,
                             "table_tsv": out.name, "table_csv": out.with_suffix(".csv").name}}}}
out.with_name(name + ".cellMarkers.decisions.json").write_text(json.dumps(decisions))
print("cellMarkers ok")
"""


@pytest.fixture
def stub_bin(tmp_path):
    d = tmp_path / "stubbin"
    d.mkdir()
    p = d / "cellMarkers"
    p.write_text(MARKERS_STUB)
    p.chmod(0o755)
    return d


@pytest.fixture
def make_client(tmp_path, stub_bin, monkeypatch):
    def make(**env):
        h5 = tmp_path / "in.h5"
        h5.write_bytes(b"not really an h5 file")
        wf = Workflow()
        wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
        e = dict(os.environ, PATH=f"{stub_bin}{os.pathsep}{os.environ['PATH']}", **env)
        return TestClient(create_app(wf, runner=JobRunner(env=e))), wf
    return make


def write_cluster(out: Path, leiden=("0", "0", "1", "1", "2", "2"), genes=GENES, realistic=False) -> Path:
    """A cluster store in AnnData zarr layout (what cellCluster writes): obs/leiden, var/_index, var/gene_ids, X.
    `realistic`: Poisson counts in layers/counts and log1p(counts) in X, for the R tests."""
    store = out / STORES["cluster"]
    store.parent.mkdir(parents=True, exist_ok=True)
    n = len(leiden)
    layers = {}
    if realistic:
        counts = np.random.default_rng(1).poisson(2.0, (n, len(genes))).astype(np.float32)
        layers["counts"] = sparse.csr_matrix(counts)
        x = sparse.csr_matrix(np.log1p(counts * 1e4 / counts.sum(1, keepdims=True).clip(1)).astype(np.float32))
    else:
        x = sparse.csr_matrix(np.arange(n * len(genes), dtype=np.float32).reshape(n, len(genes)) % 3)
    obs = pd.DataFrame({"leiden": pd.Categorical(list(leiden))}, index=[f"c{i}" for i in range(n)])
    var = pd.DataFrame({"gene_ids": [i for _, i in genes]}, index=[s for s, _ in genes])
    anndata.AnnData(X=x, obs=obs, var=var, layers=layers).write_zarr(store)
    return store


def _put(group, name, data):
    make = getattr(group, "create_array", None) or group.create_dataset
    make(name, data=data)


def mark_upstream(wf: Workflow, out: Path) -> None:
    """Pretend every phase upstream of markers ran and wrote its store (the cluster store is real)."""
    for p in wf.upstream("markers"):
        wf.mark_run(p, str(out / STORES[p]))


def run_markers(client, timeout=60):
    job = client.post("/api/phases/markers/run")
    assert job.status_code == 200, job.text
    job = job.json()
    t0 = time.time()
    while time.time() - t0 < timeout:
        info = client.get(f"/api/jobs/{job['id']}").json()
        if info["state"] in ("done", "failed", "cancelled"):
            return info
        time.sleep(0.05)
    raise AssertionError("markers job did not finish")


@pytest.fixture
def ran(make_client, tmp_path):
    """A client with markers run once on the stub: contrasts '0+1 vs 2' and '3 vs rest'-free set."""
    client, wf = make_client()
    out = tmp_path / "out"
    out.mkdir(parents=True, exist_ok=True)
    write_cluster(out)
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0", "1"], b=["2"])])
    mark_upstream(wf, out)
    info = run_markers(client)
    assert info["state"] == "done" and info["exit"] == 0, info
    return client, wf, out


# --- command line -------------------------------------------------------------------------------

def test_command_line_list_case_off_switches_and_defaults(tmp_path):
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = "in.h5", str(tmp_path / "out")
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0", "1"], b=["2"]),
                                                   Contrast(a=["3"], b="rest")], only_pos=False)
    stage = build(wf, ("markers",))[-1]
    argv = stage.argv
    assert argv[0] == "cellMarkers"
    assert argv[argv.index("-o") + 1].endswith("/06_markers.tsv")
    assert argv[argv.index("--contrast") + 1] == "0,1:2"
    assert argv[argv.index("--contrast", argv.index("--contrast") + 1) + 1] == "3:rest"
    assert argv[argv.index("--only-pos") + 1] == "false"
    assert "--seed" in argv and "-p" in argv
    assert [Path(p).name for p in stage.extra_outputs] == ["06_markers.csv"]


def test_command_line_defaults_are_not_passed(tmp_path):
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = "in.h5", str(tmp_path / "out")
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0"], b=["1"])])
    argv = build(wf, ("markers",))[-1].argv
    assert "--min-pct" not in argv and "--min-logfc" not in argv and "--p-adjust" not in argv
    assert "--only-pos" not in argv  # default True is the tool's own default, nothing sent


# --- validation and locks -----------------------------------------------------------------------

def test_run_without_cluster_store_is_409(make_client, tmp_path):
    client, wf = make_client()
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0"], b=["1"])])
    assert client.post("/api/phases/markers/run").status_code == 409


def test_run_with_unknown_group_is_422_and_names_it(make_client, tmp_path):
    client, wf = make_client()
    out = tmp_path / "out"
    out.mkdir(parents=True, exist_ok=True)
    write_cluster(out)
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0"], b=["9"])])
    mark_upstream(wf, out)
    r = client.post("/api/phases/markers/run")
    assert r.status_code == 422
    assert "contrast 1 (0 vs 9): group '9' does not exist in 'leiden' (have: 0 to 2)" in r.json()["detail"]


def test_bad_contrast_params_are_422(make_client):
    client, _ = make_client()
    r = client.put("/api/workflow/params", json=dict(phase="markers", values=dict(contrasts=[dict(a=[], b=["1"])])))
    assert r.status_code == 422


def test_stale_contrast_naming_removed_group_is_refused(ran, tmp_path):
    client, _wf, out = ran
    write_cluster(out, leiden=("0", "0", "1", "1", "1", "1"))  # group 2 is gone
    assert client.post("/api/phases/markers/run").status_code == 422


def test_lock_refuses_run_and_params_then_reopen(ran):
    client, wf, out = ran
    for p in PHASES[: PHASES.index("cluster") + 1]:  # a lock needs a current run and every earlier phase locked
        if wf.active(p):
            wf.mark_run(p, str(out / STORES[p]))
            assert client.post(f"/api/phases/{p}/lock").status_code == 200, p
    assert client.post("/api/phases/markers/lock").json()["status"]["markers"] == "locked"
    assert client.post("/api/phases/markers/run").status_code == 409
    assert client.put("/api/workflow/params", json=dict(phase="markers", values=dict(min_pct=0.1))).status_code == 409
    assert client.post("/api/phases/markers/reopen").json()["status"]["markers"] == "open"


def test_upstream_param_change_makes_markers_stale(ran):
    client, wf, _ = ran
    assert client.get("/api/workflow").json()["is_current"]["markers"] is True
    wf.set("cluster", resolution=0.9)
    assert client.get("/api/workflow").json()["is_current"]["markers"] is False


# --- run, reads, export --------------------------------------------------------------------------

def test_run_writes_table_decisions_and_sidecar(ran):
    client, _wf, out = ran
    tsv = out / STORES["markers"]
    assert tsv.is_file() and tsv.with_suffix(".csv").is_file()
    assert (out / "06_markers.cellMarkers.decisions.json").is_file()
    st = client.get("/api/workflow").json()
    assert st["runs"]["markers"]["resolved"] == {}
    assert "markers" not in st["warnings"]  # no warnings: the key is omitted


def test_table_shape_pagination_sort_and_filters(ran):
    client, _, _ = ran
    t = client.get("/api/data/markers/table").json()
    assert set(t) == {"contrast", "contrasts", "p_adjust", "p_caveat", "total", "offset", "limit", "rows"}
    assert t["contrast"] == "0+1 vs 2" and t["contrasts"] == ["0+1 vs 2"]
    assert t["p_adjust"] == "bh" and t["total"] == 4 and t["offset"] == 0 and t["limit"] == 100
    row = t["rows"][0]
    assert set(row) >= {"gene", "gene_id", "log2fc", "p_adj", "tested"}
    assert isinstance(row["tested"], bool) and isinstance(row["gene"], str)
    page = client.get("/api/data/markers/table?limit=2&offset=1").json()
    assert page["total"] == 4 and len(page["rows"]) == 2 and page["rows"][0]["gene"] == "GeneB"
    desc = client.get("/api/data/markers/table?sort=log2fc&order=desc").json()["rows"]
    vals = [r["log2fc"] for r in desc]
    assert vals == sorted(vals, reverse=True)
    tested = client.get("/api/data/markers/table?tested=true").json()
    assert tested["total"] == 3 and all(r["tested"] for r in tested["rows"])
    assert client.get("/api/data/markers/table?q=genec").json()["rows"][0]["gene"] == "GeneC"


def test_volcano_groups_and_dotplot_shapes(ran):
    client, _, _ = ran
    v = client.get("/api/data/markers/volcano").json()
    assert set(v) == {"contrast", "p_adjust", "min_logfc", "n", "gene", "gene_id", "log2fc", "neglog10_p_adj",
                      "z", "tested"}
    assert v["n"] == 4 and len(v["gene"]) == 4 and len(v["neglog10_p_adj"]) == 4
    g = client.get("/api/data/markers/groups").json()
    assert set(g) == {"groupby", "n_cells", "groups", "columns", "metadata", "warnings"} and g["n_cells"] == 6
    assert g["groups"] == [{"id": "0", "n": 2}, {"id": "1", "n": 2}, {"id": "2", "n": 2}]
    d = client.get("/api/data/markers/dotplot?genes=ENSG2,ENSG3").json()
    assert set(d) == {"groupby", "groups", "p_adjust", "genes", "mean", "pct"}
    assert [x["gene"] for x in d["genes"]] == ["GeneB", "GeneC"]
    assert len(d["mean"]) == 2 and len(d["mean"][0]) == 3 and len(d["pct"]) == 2 and len(d["pct"][0]) == 3
    assert client.get("/api/data/markers/dotplot?genes=NOPE").status_code == 422


def test_missing_table_and_unknown_contrast_codes(make_client):
    client, _ = make_client()
    assert client.get("/api/data/markers/table").status_code == 404
    assert client.get("/api/export/markers").status_code == 404


def test_bad_query_values_are_422(ran):
    client, _, _ = ran
    assert client.get("/api/data/markers/table?limit=0").status_code == 422
    assert client.get("/api/data/markers/table?sort=nope").status_code == 422
    assert client.get("/api/data/markers/table?contrast=nope").status_code == 404


def test_export_whole_file_and_contrast_slice(ran):
    client, _, _ = ran
    r = client.get("/api/export/markers?fmt=csv")
    assert r.status_code == 200 and r.headers["content-type"].startswith("text/csv")
    assert r.headers["content-disposition"] == 'attachment; filename="markers.csv"'
    assert r.text.splitlines()[0].split(",")[0] == "contrast"
    r = client.get("/api/export/markers?contrast=0%2B1%20vs%202")
    assert r.headers["content-disposition"] == 'attachment; filename="markers_0_1_vs_2.tsv"'
    rows = list(csv.reader(r.text.splitlines(), delimiter="\t"))
    assert rows[0][0] == "contrast" and len(rows) == 5
    assert client.get("/api/export/markers?contrast=zzz").status_code == 404
    assert client.get("/api/export/markers?fmt=xlsx").status_code == 422


def test_script_export_contains_markers_stage_without_copy(ran):
    client, _, _ = ran
    script = client.get("/api/export/script").text
    assert "cellMarkers" in script and "06_markers.tsv" in script


def test_second_identical_run_is_a_cache_hit(make_client, tmp_path, monkeypatch):
    count = tmp_path / "count.txt"
    client, wf = make_client(STUB_COUNT=str(count))
    out = tmp_path / "out"
    out.mkdir(parents=True, exist_ok=True)
    write_cluster(out)
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0"], b=["1"])])
    mark_upstream(wf, out)
    assert run_markers(client)["state"] == "done"
    assert run_markers(client)["state"] in ("done",)
    assert count.read_text().count("cellMarkers") == 1


def test_pseudobulk_rules_and_engine_refusals(make_client, tmp_path, monkeypatch):
    """pseudobulk needs a sample column (422 on PUT); a missing R refuses the run before the tool starts (409)."""
    monkeypatch.setenv("CELLMARKERS_RSCRIPT", str(tmp_path / "no-Rscript"))
    client, wf = make_client()
    write_cluster(tmp_path / "out")
    put = lambda **v: client.put("/api/workflow/params", json=dict(phase="markers", values=v))  # noqa: E731
    r = put(test="pseudobulk")
    assert r.status_code == 422 and "pseudobulk needs sample" in r.json()["detail"]
    r = put(test="mast")
    assert r.status_code == 200
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0"], b=["1"])])
    mark_upstream(wf, tmp_path / "out")
    r = client.post("/api/phases/markers/run")
    assert r.status_code == 409
    assert r.json()["detail"] == "mast needs R with MAST; not available in this image"


def test_engines_route_reports_missing_and_fake_r(make_client, tmp_path, monkeypatch):
    from cellTools.ui.server import rengine

    monkeypatch.setenv("CELLMARKERS_RSCRIPT", str(tmp_path / "no-Rscript"))
    client, _wf = make_client()
    assert client.get("/api/data/markers/engines").json() == {
        "rscript": None, "r": None, "mast": None, "edger": None}
    fake = tmp_path / "Rscript"
    fake.write_text("#!/bin/sh\nprintf 'R version 4.5.3 (2026-01-01)\\nMAST 1.36.0\\nedgeR \\n'\n")
    fake.chmod(0o755)
    monkeypatch.setenv("CELLMARKERS_RSCRIPT", str(fake))
    monkeypatch.setattr(rengine, "_cache", {})
    assert client.get("/api/data/markers/engines").json() == {
        "rscript": str(fake), "r": "4.5.3", "mast": "1.36.0", "edger": None}
    assert rengine.missing("pseudobulk") == "pseudobulk needs R with edgeR; not available in this image"
    assert rengine.missing("mast") is None and rengine.missing("wilcoxon") is None


def test_pseudobulk_side_with_fewer_than_three_samples_is_422(make_client, tmp_path, monkeypatch):
    """Side a (leiden 0+1) holds samples S1 and S2, side b (leiden 2) only S3: refused under min_cells 1."""
    fake = tmp_path / "Rscript"
    fake.write_text("#!/bin/sh\nprintf 'R version 4.5.3 (2026-01-01)\\nMAST 1.36.0\\nedgeR 4.10.7\\n'\n")
    fake.chmod(0o755)
    monkeypatch.setenv("CELLMARKERS_RSCRIPT", str(fake))
    client, wf = make_client()
    out = tmp_path / "out"
    write_cluster(out)
    meta = _meta_file(tmp_path / "meta.tsv", CELLS)
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0", "1"], b=["2"])])
    assert client.put("/api/workflow/params", json=dict(phase="markers", values=dict(
        sample="sample", test="pseudobulk", metadata=str(meta), min_cells=1))).status_code == 200
    mark_upstream(wf, out)
    r = client.post("/api/phases/markers/run")
    assert r.status_code == 422
    assert r.json()["detail"] == ("contrast 1 (0+1 vs 2): pseudobulk needs at least 3 samples per side "
                                  "(a: 2, b: 1)")


 # --- real chain: the Rust cellMarkers on a cluster store made by the test ---------------------------

REAL_BIN = Path("/scratch/local/nano/home/.cache/nono-tmp/cargo-target-feat-cellmarkers-tool/release/cellMarkers-rs")


@pytest.fixture
def real_bin_dir(tmp_path, monkeypatch):
    """CELLTOOLS_BIN_DIR with cellMarkers -> the built cellMarkers-rs; skips when it is not built here."""
    if not REAL_BIN.is_file():
        pytest.skip(f"{REAL_BIN} not built: build cellMarkers-rs on feat/cellmarkers-tool first")
    d = tmp_path / "realbin"
    d.mkdir()
    for name in ("cellMarkers", "cellMarkers-rs"):
        (d / name).symlink_to(REAL_BIN)
    monkeypatch.setenv("CELLTOOLS_BIN_DIR", str(d))
    return d


CELLS = [("c0", "S1", "ctrl"), ("c1", "S1", "ctrl"), ("c2", "S2", "ctrl"), ("c3", "S2", "treat"),
         ("c4", "S3", "treat"), ("c5", "S3", "treat")]


def _meta_file(path: Path, rows: list[tuple[str, ...]], header=("barcode", "sample", "condition")) -> Path:
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    return path


def test_metadata_put_rules_are_422(make_client, tmp_path):
    client, _wf = make_client()
    write_cluster(tmp_path / "out")
    put = lambda **v: client.put("/api/workflow/params", json=dict(phase="markers", values=v))  # noqa: E731
    r = put(metadata=str(_meta_file(tmp_path / "partial.tsv", CELLS[:4])))
    assert r.status_code == 422
    assert "2 cell(s) of the cluster store are missing from the metadata file (first 5: c4, c5)" in r.json()["detail"]
    r = put(metadata=str(_meta_file(tmp_path / "clash.tsv", [(b, c) for b, _, c in CELLS], header=("barcode", "leiden"))))
    assert r.status_code == 422 and "metadata column 'leiden' is also a column of the cluster store" in r.json()["detail"]
    assert put(metadata=str(_meta_file(tmp_path / "dup.tsv", [*CELLS, ("c0", "S1", "ctrl")]))).status_code == 422
    assert put(metadata=str(tmp_path / "absent.tsv")).status_code == 422
    wide = _meta_file(tmp_path / "wide.tsv", [(f"x{i}", "S", f"v{i}") for i in range(101)] + CELLS)
    r = put(metadata=str(wide), groupby="condition")
    assert r.status_code == 422 and "distinct values (more than 100)" in r.json()["detail"]


def test_run_with_metadata_missing_a_cell_is_409(make_client, tmp_path):
    client, wf = make_client()
    out = tmp_path / "out"
    out.mkdir()
    write_cluster(out)
    meta = _meta_file(tmp_path / "meta.tsv", CELLS)
    wf.set("markers", groupby="leiden", metadata=str(meta), contrasts=[Contrast(a=["0"], b=["1"])])
    mark_upstream(wf, out)
    _meta_file(meta, CELLS[:1])
    r = client.post("/api/phases/markers/run")
    assert r.status_code == 409 and "missing from the metadata file" in r.json()["detail"]


def test_groups_route_with_metadata_and_groupby_param(make_client, tmp_path):
    client, wf = make_client()
    out = tmp_path / "out"
    out.mkdir()
    write_cluster(out)
    meta = _meta_file(tmp_path / "meta.tsv", [*CELLS, ("c9", "S9", "")])
    wf.set("markers", groupby="leiden", metadata=str(meta), contrasts=[Contrast(a=["0"], b=["1"])])
    mark_upstream(wf, out)
    g = client.get("/api/data/markers/groups?groupby=condition").json()
    assert set(g) == {"groupby", "n_cells", "groups", "columns", "metadata", "warnings"}
    assert g["groupby"] == "condition" and g["n_cells"] == 6
    assert g["groups"] == [{"id": "ctrl", "n": 3}, {"id": "treat", "n": 3}]
    assert [c["name"] for c in g["columns"]] == ["leiden", "sample", "condition"]
    assert g["columns"][0]["source"] == "store" and g["columns"][0]["usable"] is True
    assert g["columns"][2] == {"name": "condition", "source": "metadata", "n_distinct": 2, "na": 1,
                               "usable": True, "reason": None}
    assert g["metadata"] == {"path": str(meta), "rows": 7, "extra_rows": 1, "missing_cells": 0}
    assert g["warnings"] == ["1 row(s) of the metadata file are not cells of the store (ignored)"]
    s = client.get("/api/data/markers/groups?groupby=sample").json()
    assert s["groups"] == [{"id": "S1", "n": 2}, {"id": "S2", "n": 2}, {"id": "S3", "n": 2}]
    assert client.get("/api/data/markers/groups?groupby=nope").status_code == 422


def test_metadata_content_change_flips_stale_touch_does_not(make_client, tmp_path):
    client, wf = make_client()
    out = tmp_path / "out"
    out.mkdir()
    write_cluster(out)
    meta = _meta_file(tmp_path / "meta.tsv", CELLS)
    wf.set("markers", groupby="leiden", metadata=str(meta), contrasts=[Contrast(a=["0"], b=["1"])])
    mark_upstream(wf, out)
    assert run_markers(client)["state"] == "done"
    assert client.get("/api/workflow").json()["is_current"]["markers"] is True
    os.utime(meta, (time.time() + 60, time.time() + 60))
    assert client.get("/api/workflow").json()["is_current"]["markers"] is True
    _meta_file(meta, [(b, s, c.replace("ctrl", "CTRL")) for b, s, c in CELLS])
    assert client.get("/api/workflow").json()["is_current"]["markers"] is False


@functools.lru_cache(maxsize=1)
def _binary_has_metadata() -> bool:
    return "--metadata" in subprocess.run([str(REAL_BIN), "--help"], check=False, capture_output=True, text=True).stdout


@pytest.mark.skipif(not REAL_BIN.is_file() or not _binary_has_metadata(),
                    reason="cellMarkers-rs not built, or built without --metadata")
def test_real_cellmarkers_within_on_metadata(real_bin_dir, tmp_path):
    h5 = tmp_path / "in.h5"
    h5.write_bytes(b"not really an h5 file")
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
    out = tmp_path / "out"
    out.mkdir()
    write_cluster(out, leiden=("0",) * 30 + ("1",) * 30 + ("2",) * 30)
    meta = _meta_file(tmp_path / "meta.tsv", [(f"c{i}", "S1" if i % 2 else "S2", "x") for i in range(90)])
    wf.set("markers", groupby="leiden", metadata=str(meta), min_pct=0.0, min_logfc=0.0,
           contrasts=[Contrast(a=["0"], b=["1"], within=Within(column="sample", ids=["S1"]))])
    mark_upstream(wf, out)
    e = dict(os.environ, PATH=f"{real_bin_dir}{os.pathsep}{os.environ['PATH']}")
    client = TestClient(create_app(wf, runner=JobRunner(env=e)))
    info = run_markers(client, timeout=120)
    assert info["state"] == "done" and info["exit"] == 0, info
    lines = (out / STORES["markers"]).read_text().splitlines()
    assert lines[0].split("\t")[-1] == "within" and lines[1].split("\t")[-1] == "sample=S1"


def test_real_cellmarkers_runs_on_cluster_store(real_bin_dir, tmp_path):
    h5 = tmp_path / "in.h5"
    h5.write_bytes(b"not really an h5 file")
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
    out = tmp_path / "out"
    out.mkdir()
    write_cluster(out, leiden=("0",) * 30 + ("1",) * 30 + ("2",) * 30)
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0"], b=["1", "2"])], min_pct=0.0, min_logfc=0.0)
    mark_upstream(wf, out)
    e = dict(os.environ, PATH=f"{real_bin_dir}{os.pathsep}{os.environ['PATH']}")
    client = TestClient(create_app(wf, runner=JobRunner(env=e)))
    info = run_markers(client, timeout=120)
    assert info["state"] == "done" and info["exit"] == 0, info
    t = client.get("/api/data/markers/table?limit=1000").json()
    assert t["contrast"] == "0 vs 1+2" and t["total"] == 4
    assert {r["gene"] for r in t["rows"]} == {g for g, _ in GENES}
    assert all(isinstance(r["tested"], bool) for r in t["rows"])
    assert (out / "06_markers.cellMarkers.decisions.json").is_file()


@pytest.mark.parametrize("test", ["mast", "pseudobulk"])
def test_real_cellmarkers_mast_and_pseudobulk(real_bin_dir, tmp_path, test):
    from cellTools.ui.server import rengine

    if not REAL_BIN.is_file() or f"{test}" not in subprocess.run(
            [str(REAL_BIN), "--help"], check=False, capture_output=True, text=True).stdout:
        pytest.skip(f"cellMarkers-rs not built, or built without --test {test}: rebuild it to run this check")
    if rengine.missing(test):
        pytest.skip(rengine.missing(test))
    h5 = tmp_path / "in.h5"
    h5.write_bytes(b"not really an h5 file")
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
    out = tmp_path / "out"
    out.mkdir()
    write_cluster(out, leiden=("0",) * 30 + ("1",) * 30 + ("2",) * 30, realistic=True)
    meta = _meta_file(tmp_path / "meta.tsv", [(f"c{i}", f"S{i % 3 + 1}", "x") for i in range(90)])
    wf.set("markers", groupby="leiden", metadata=str(meta), sample="sample", test=test,
           min_pct=0.0, min_logfc=0.0, contrasts=[Contrast(a=["0"], b=["1"])])
    mark_upstream(wf, out)
    e = dict(os.environ, PATH=f"{real_bin_dir}{os.pathsep}{os.environ['PATH']}")
    client = TestClient(create_app(wf, runner=JobRunner(env=e)))
    info = run_markers(client, timeout=600)
    assert info["state"] == "done" and info["exit"] == 0, info
    assert f'"name": "{test}"' in (out / "06_markers.cellMarkers.decisions.json").read_text()
