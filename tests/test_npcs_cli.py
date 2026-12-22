"""Automatic number of PCs: cellRNA --select-pcs, `--n-dims auto-*` downstream, cellDoublet --n-pcs auto-*.

Synthetic counts: 4 cell types with their own marker genes, so the data has 3 real between-type
directions on top of Poisson noise. Both methods must land in a generous window around that.
"""
import subprocess

import h5py
import numpy as np
import pytest
from rna_qc import run_qc

from cellTools._bin import find_binary
from cellTools.celldoublet_rna import _find as find_doublet
from cellTools.cellrna import _find as find_rna

anndata = pytest.importorskip("anndata")

N_PER, N_TYPES, N_GENES, N_MARK = 150, 4, 400, 40
N_CELLS = N_PER * N_TYPES


def _write_h5(path):
    rng = np.random.default_rng(1)
    base = rng.gamma(2.0, 0.5, size=N_GENES)
    counts = np.zeros((N_CELLS, N_GENES), dtype=np.int64)
    for t in range(N_TYPES):
        lam = base.copy()
        lam[t * N_MARK:(t + 1) * N_MARK] *= 8
        counts[t * N_PER:(t + 1) * N_PER] = rng.poisson(lam, size=(N_PER, N_GENES))
    genes = [f"G{i}" for i in range(N_GENES)]
    m = counts.T
    rows, cols = np.nonzero(m)
    order = np.lexsort((rows, cols))
    rows, cols = rows[order], cols[order]
    indptr = np.cumsum(np.concatenate([[0], np.bincount(cols, minlength=N_CELLS)]))
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("data", data=m[rows, cols].astype(np.int32))
        g.create_dataset("indices", data=rows.astype(np.int64))
        g.create_dataset("indptr", data=indptr.astype(np.int64))
        g.create_dataset("shape", data=np.array([N_GENES, N_CELLS], dtype=np.int32))
        g.create_dataset("barcodes", data=np.array([f"C{c:04d}-1".encode() for c in range(N_CELLS)]))
        feat = g.create_group("features")
        feat.create_dataset("id", data=np.array([f"ENSG{i:05d}".encode() for i in range(N_GENES)]))
        feat.create_dataset("name", data=np.array([s.encode() for s in genes]))
        feat.create_dataset("feature_type", data=np.array([b"Gene Expression"] * N_GENES))


def _scrna(h5, out, *extra):
    qc = out.with_suffix(".qc.zarr")
    q = run_qc(h5, qc, "--min-genes", "50", "--max-pct-mt", "100")
    assert q.returncode == 0, q.stderr
    return subprocess.run(
        [find_rna(), "-i", str(qc), "-o", str(out), "--n-pcs", "20", "--n-hvg", "300", "-p", "2", *extra],
        check=False, capture_output=True, text=True,
    )


def _stats(path):
    lines = path.read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]


@pytest.fixture(scope="module")
def stores(tmp_path_factory):
    d = tmp_path_factory.mktemp("npcs")
    _write_h5(d / "toy.h5")
    for name, extra in [("default", []), ("both", ["--select-pcs", "both", "--jackstraw-replicates", "30",
                                                    "--jackstraw-prop", "0.05"]),
                        ("both2", ["--select-pcs", "both", "--jackstraw-replicates", "30",
                                   "--jackstraw-prop", "0.05"])]:
        r = _scrna(d / "toy.h5", d / f"{name}.zarr", *extra)
        assert r.returncode == 0, r.stderr
    return d


def test_default_run_is_unchanged(stores):
    a = anndata.read_zarr(stores / "default.zarr")
    b = anndata.read_zarr(stores / "both.zarr")
    assert not (stores / "default.zarr.pca_stats.tsv").exists()
    assert set(a.uns) == {"pca_variance_ratio"}
    assert a.obsm["X_pca"].shape == (N_CELLS, 20)
    # selection never touches the embedding
    assert np.array_equal(a.obsm["X_pca"], b.obsm["X_pca"])


def test_select_pcs_both_writes_table_and_uns(stores):
    ad = anndata.read_zarr(stores / "both.zarr")
    assert ad.obsm["X_pca"].shape == (N_CELLS, 20)
    e, j = int(ad.uns["pca_n_pcs_elbow"]), int(ad.uns["pca_n_pcs_jackstraw"])
    real = N_TYPES - 1
    assert real - 1 <= e <= real + 3, e
    assert real <= j <= real + 6, j
    rows = _stats(stores / "both.zarr.pca_stats.tsv")
    assert len(rows) == 20
    assert [r["pc"] for r in rows][:3] == ["1", "2", "3"]
    assert sum(r["is_elbow"] == "true" for r in rows) == 1
    assert sum(r["selected_jackstraw"] == "true" for r in rows) == j
    assert float(rows[0]["jackstraw_p"]) < 1e-6
    assert float(rows[-1]["cum_variance_ratio"]) <= 1.0


def test_jackstraw_deterministic_for_a_seed(stores):
    assert (stores / "both.zarr.pca_stats.tsv").read_text() == (stores / "both2.zarr.pca_stats.tsv").read_text()


def test_cellneighbors_auto_dims(stores, tmp_path):
    import shutil
    uns = anndata.read_zarr(stores / "both.zarr").uns
    for name, key in [("both", "pca_n_pcs_elbow"), ("both", "pca_n_pcs_jackstraw"), ("default", "pca_n_pcs_elbow")]:
        work = tmp_path / f"{name}_{key}.zarr"
        shutil.copytree(stores / f"{name}.zarr", work)
        spec = "auto-elbow" if key.endswith("elbow") else "auto-jackstraw"
        r = subprocess.run([find_binary("cellNeighbors-rs"), "-i", str(work), "--n-dims", spec, "-k", "10", "-p", "2"],
                           check=False, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        # the on-the-fly elbow of the default store equals the one cellRNA stored
        assert f"using the first {int(uns[key])} of 20" in r.stderr


def test_cellneighbors_auto_jackstraw_needs_cellrna_selection(stores, tmp_path):
    import shutil
    work = tmp_path / "d.zarr"
    shutil.copytree(stores / "default.zarr", work)
    r = subprocess.run([find_binary("cellNeighbors-rs"), "-i", str(work), "--n-dims", "auto-jackstraw", "-p", "2"],
                       check=False, capture_output=True, text=True)
    assert r.returncode != 0
    assert "--select-pcs" in r.stderr
    r = subprocess.run([find_binary("cellNeighbors-rs"), "-i", str(work), "--n-dims", "auto", "-p", "2"],
                       check=False, capture_output=True, text=True)
    assert r.returncode != 0 and "auto-elbow" in r.stderr


@pytest.mark.parametrize("mode", ["auto-elbow", "auto-jackstraw"])
def test_celldoublet_auto_n_pcs(stores, tmp_path, mode):
    out = tmp_path / "dbl.zarr"
    r = subprocess.run(
        [find_doublet(), "-i", str(stores / "default.zarr"), "-o", str(out), "--n-pcs", mode, "--max-pcs", "20",
         "--jackstraw-replicates", "20", "--jackstraw-prop", "0.05", "--threshold", "0.9", "-p", "2"],
        check=False, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    assert "fitted PCs" in r.stderr
    rows = _stats(tmp_path / "dbl.pca_stats.tsv")
    assert len(rows) == 20


def test_select_pcs_asymptote_writes_uns_and_leaves_embedding(stores, tmp_path):
    out = tmp_path / "asy.zarr"
    h5 = stores / "toy.h5"
    r = _scrna(h5, out, "--select-pcs", "asymptote")
    assert r.returncode == 0, r.stderr
    ad = anndata.read_zarr(out)
    m = int(ad.uns["pca_n_pcs_asymptote"])
    assert N_TYPES - 1 <= m <= 20, m
    assert f"--select-pcs asymptote: {m} of 20 PCs" in r.stderr  # the choice is printed
    assert "pca_n_pcs_elbow" not in ad.uns and "pca_n_pcs_jackstraw" not in ad.uns
    # the embedding is that of the default run: only uns gains a key
    assert np.array_equal(ad.obsm["X_pca"], anndata.read_zarr(stores / "default.zarr").obsm["X_pca"])


def test_cellneighbors_auto_asymptote_stored_and_on_the_fly_agree(stores, tmp_path):
    import shutil
    out = tmp_path / "asy.zarr"
    assert _scrna(stores / "toy.h5", out, "--select-pcs", "asymptote").returncode == 0
    m = int(anndata.read_zarr(out).uns["pca_n_pcs_asymptote"])
    work = tmp_path / "plain.zarr"
    shutil.copytree(stores / "default.zarr", work)  # no stored choice: computed from uns/pca_variance_ratio
    for store in (out, work):
        r = subprocess.run([find_binary("cellNeighbors-rs"), "-i", str(store), "--n-dims", "auto-asymptote", "-k", "10",
                            "-p", "2"], check=False, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        assert f"using the first {m} of 20" in r.stderr


def test_select_pcs_rejects_unknown_rule(stores, tmp_path):
    r = _scrna(stores / "toy.h5", tmp_path / "x.zarr", "--select-pcs", "auto")
    assert r.returncode != 0 and "asymptote" in r.stderr
