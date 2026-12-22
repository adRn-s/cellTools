"""decisions.json sidecars of cellRNA, cellNeighbors, cellCluster and cellDoublet-rna (docs/cellstudio/guide.md, decisions.json)."""
import json
import subprocess

import numpy as np
import pytest
from rna_qc import run_qc
from test_celldoublet_rna_cli import _make_counts
from test_celldoublet_rna_cli import _write_h5 as write_doublet_h5

from cellTools._bin import find_binary

pytest.importorskip("anndata")

SIDE = ".decisions.json"


def _run(tool, *args):
    r = subprocess.run([find_binary(tool), *map(str, args)], check=False, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r


def _side(store, tool):
    stem = store.name.removesuffix(".zarr")
    return json.loads((store.parent / f"{stem}.{tool}{SIDE}").read_text())


def _head(d, tool, phase):
    assert d["schema"] == 1 and d["tool"] == tool and d["phase"] == phase
    assert set(d) == {"schema", "tool", "version", "phase", "resolved", "rules", "counts", "warnings", "diagnostics"}
    assert set(d["resolved"]) == set(d["rules"])


@pytest.fixture(scope="module")
def chain(tmp_path_factory):
    d = tmp_path_factory.mktemp("decisions")
    counts, names = _make_counts()
    write_doublet_h5(d / "toy.h5", counts, names)
    assert run_qc(d / "toy.h5", d / "toy.qc.zarr", "--min-genes", "50").returncode == 0
    _run("cellRNA-rs", "-i", d / "toy.qc.zarr", "-o", d / "rna.zarr", "--n-hvg", "200", "--n-pcs", "20",
         "--select-pcs", "both", "--jackstraw-replicates", "20", "-p", 2)
    return d, len(names)


def test_cellrna_sidecar(chain):
    d, n = chain
    j = _side(d / "rna.zarr", "cellRNA")
    _head(j, "cellRNA", "features")
    assert j["resolved"] == {}
    c = j["counts"]
    assert c["cells_in"] == n and c["cells_kept"] <= n and c["hvg"] == 200
    assert 0 < c["genes_kept"] <= c["genes_in"] == 400
    g = j["diagnostics"]
    assert g["n_pcs"] == 20
    assert 1 <= g["n_pcs_elbow"] <= 20 and g["n_pcs_jackstraw"] is not None
    assert g["n_pcs_asymptote"] is None
    assert g["pca_stats_tsv"] == f"{d / 'rna.zarr'}.pca_stats.tsv"
    assert (d / "rna.zarr.pca_stats.tsv").exists()


def test_cellrna_sidecar_without_selection_has_null_pcs(chain, tmp_path):
    d, _ = chain
    _run("cellRNA-rs", "-i", d / "toy.qc.zarr", "-o", tmp_path / "r.zarr", "--n-hvg", "200", "--n-pcs", "10", "-p", 2)
    g = _side(tmp_path / "r.zarr", "cellRNA")["diagnostics"]
    assert g["n_pcs"] == 10 and g["pca_stats_tsv"] is None
    assert g["n_pcs_elbow"] is None and g["n_pcs_asymptote"] is None and g["n_pcs_jackstraw"] is None


def test_neighbors_and_cluster_sidecars(chain, tmp_path):
    d, _ = chain
    import shutil

    work = tmp_path / "04_graph.zarr"
    shutil.copytree(d / "rna.zarr", work)
    r = _run("cellNeighbors-rs", "-i", work, "--n-dims", "auto-elbow", "-k", "auto", "-p", 2)
    j = _side(work, "cellNeighbors")
    _head(j, "cellNeighbors", "graph")
    assert (tmp_path / "04_graph.cellNeighbors.decisions.json").exists()
    k, dims = j["diagnostics"]["k"], j["diagnostics"]["n_dims"]
    assert j["resolved"] == dict(use_pcs=dims, n_neighbors=k)
    assert f"k={k} non-self" in r.stderr
    assert j["counts"]["cells"] > 0 and j["diagnostics"]["method"] == "exact"

    # fixed values are not "resolved"
    fixed = tmp_path / "fixed.zarr"
    shutil.copytree(d / "rna.zarr", fixed)
    _run("cellNeighbors-rs", "-i", fixed, "--n-dims", "7", "-k", "9", "-p", 2)
    jf = _side(fixed, "cellNeighbors")
    assert jf["resolved"] == {} and jf["diagnostics"]["k"] == 9 and jf["diagnostics"]["n_dims"] == 7

    r = _run("cellCluster-rs", "-i", work, "--resolution", "auto", "--resolution-max", "1.0", "-p", 2)
    j = _side(work, "cellCluster")
    _head(j, "cellCluster", "cluster")
    res = j["resolved"]["resolution"]
    crit = j["diagnostics"]["criterion"]
    assert [c["resolution"] for c in crit] == [0.2, 0.4, 0.6, 0.8, 1.0]
    assert [c["resolution"] for c in crit if c["chosen"]] == [res]
    assert all(set(c) >= {"resolution", "clusters", "mean_pairwise_ari", "modularity"} for c in crit)
    assert f"auto chose {res:g}" in r.stderr
    assert j["counts"]["clusters"] >= 1
    assert -1 <= j["diagnostics"]["modularity"] <= 1

    # sweep: same row shape, no resolved values
    r = _run("cellCluster-rs", "-i", work, "--mode", "sweep", "--resolution-max", "0.6", "-p", 2)
    j = _side(work, "cellCluster")
    assert j["resolved"] == {} and j["diagnostics"]["mode"] == "sweep"
    rows = j["diagnostics"]["criterion"]
    assert len(rows) == 3 and rows[0]["mean_pairwise_ari"] is None
    out_rows = [ln.split("\t") for ln in r.stdout.splitlines()[1:]]
    assert [x["clusters"] for x in rows] == [int(o[1]) for o in out_rows]
    assert "sweep resolution" not in r.stderr and out_rows[0][0] == "0.2"
    default_out = r.stdout
    assert _run("cellCluster-rs", "-i", work, "--mode", "sweep", "--resolution-max", "0.6", "-p", 2,
                "--sweep-seeds", "1").stdout == default_out

    # sweep with seeds: stability in every row, progress per resolution on stderr, no chosen flag
    r = _run("cellCluster-rs", "-i", work, "--mode", "sweep", "--resolution-max", "0.6", "-p", 2,
             "--sweep-seeds", "3")
    j = _side(work, "cellCluster")
    assert j["resolved"] == {} and j["diagnostics"]["mode"] == "sweep"
    rows = j["diagnostics"]["criterion"]
    assert [x["resolution"] for x in rows] == [0.2, 0.4, 0.6]
    for x in rows:
        assert 0 <= x["mean_pairwise_ari"] <= 1 and 0 <= x["min_pairwise_ari"] <= x["mean_pairwise_ari"] + 1e-9
        assert x["clusters_sd"] >= 0 and "chosen" not in x and -1 <= x["modularity"] <= 1
    assert r.stdout.splitlines()[0].split("\t")[3] == "mean_pairwise_ari" and len(r.stdout.splitlines()) == 4
    assert r.stderr.count("sweep resolution") == 3 and "3/3" in r.stderr
    bad = subprocess.run([find_binary("cellCluster-rs"), "-i", str(work), "--mode", "sweep", "--sweep-seeds", "0"],
                         check=False, capture_output=True, text=True)
    assert bad.returncode != 0 and "--sweep-seeds must be >= 1" in bad.stderr


def test_neighbors_auto_asymptote(chain, tmp_path):
    d, _ = chain
    import shutil

    work = tmp_path / "a.zarr"
    shutil.copytree(d / "rna.zarr", work)
    _run("cellNeighbors-rs", "-i", work, "--n-dims", "auto-asymptote", "-k", "10", "-p", 2)
    j = _side(work, "cellNeighbors")
    assert 3 <= j["resolved"]["use_pcs"] <= 20 and "n_neighbors" not in j["resolved"]
    assert j["diagnostics"]["n_dims"] == j["resolved"]["use_pcs"]


def test_doublet_sidecar(chain, tmp_path):
    d, n = chain
    out = tmp_path / "nodbl.zarr"
    _run("cellDoublet-rna-rs", "-i", d / "rna.zarr", "-o", out, "--seed", 3, "--n-pcs", 10, "--n-neighbors", 15, "-p", 2)
    j = _side(out, "cellDoublet-rna")
    _head(j, "cellDoublet-rna", "doublets")
    assert set(j["resolved"]) == {"threshold", "sim_ratio"}  # n_pcs and n_neighbors were fixed
    assert 0 < j["resolved"]["threshold"] < 1 and j["resolved"]["sim_ratio"] >= 1
    assert j["counts"]["cells_in"] > 0
    g = j["diagnostics"]
    assert g["threshold_rule"] in ("valley", "expected-rate fallback")
    assert g["expected_rate"] == 0.06 and g["n_pcs"] == 10 and g["n_neighbors"] == 15
    assert g["scores_tsv"] == str(tmp_path / "nodbl.doublet_scores.tsv")
    assert g["hist_tsv"] == str(tmp_path / "nodbl.doublet_hist.tsv")
    rows = (tmp_path / "nodbl.doublet_scores.tsv").read_text().splitlines()[1:]
    assert j["counts"]["flagged"] == sum(r.split("\t")[2] == "true" for r in rows)

    # all auto, numeric threshold: n_pcs / n_neighbors resolved, threshold not
    out2 = tmp_path / "auto.zarr"
    _run("cellDoublet-rna-rs", "-i", d / "rna.zarr", "-o", out2, "--seed", 3, "--threshold", 0.3, "-p", 2)
    j = _side(out2, "cellDoublet-rna")
    assert set(j["resolved"]) == {"sim_ratio", "n_neighbors", "n_pcs"}
    assert j["diagnostics"]["threshold_rule"] == "user" and j["diagnostics"]["threshold"] == 0.3
    assert np.isclose(j["resolved"]["sim_ratio"] * n, j["diagnostics"]["n_simulated"], atol=1)
