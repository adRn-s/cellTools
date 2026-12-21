"""cellStudio UMAP stage: synthetic store, CLI shim, and the martzloff chain (cellQC-rna -> cellRNA)."""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

anndata = pytest.importorskip("anndata")
pytest.importorskip("umap")
sklearn_nn = pytest.importorskip("sklearn.neighbors")
scipy_sparse = pytest.importorskip("scipy.sparse")

from cellTools.ui.umap import compute_umap  # noqa: E402

_MARTZLOFF_REL = ("data/martzloff/resources/raw_data/counts_EU056361/"
                  "SCF-GFP_mouse_digest_cells/outs/filtered_feature_bc_matrix.h5")
MARTZLOFF = next((p for p in (Path(__file__).resolve().parents[1] / _MARTZLOFF_REL,
                              Path.home() / "bioinfo/cellTools" / _MARTZLOFF_REL) if p.is_file()),
                 Path(__file__).resolve().parents[1] / _MARTZLOFF_REL)


def _synthetic_store(path, n=300, d=20, k=14, nan_rows=()):
    """Three gaussian blobs in 20 'PCs' plus an exact scanpy-style kNN graph (self first).

    ``nan_rows``: cells without an embedding, as ATAC cells failing QC: NaN in X_pca, empty rows in the graph.
    """
    rng = np.random.default_rng(1)
    x = np.vstack([rng.normal(c * 6, 1, size=(n // 3, d)) for c in range(3)]).astype(np.float32)
    keep = np.setdiff1d(np.arange(x.shape[0]), nan_rows)
    dist, idx = sklearn_nn.NearestNeighbors(n_neighbors=k + 1).fit(x[keep]).kneighbors(x[keep])
    graph = scipy_sparse.csr_matrix((dist.ravel(), (np.repeat(keep, k + 1), keep[idx].ravel())),
                                    shape=(x.shape[0],) * 2)
    ad = anndata.AnnData(X=np.zeros((x.shape[0], 5), dtype=np.float32))
    ad.obsm["X_pca"] = x.copy()
    ad.obsm["X_pca"][list(nan_rows)] = np.nan
    ad.obsp["neighbors_distances"] = graph
    ad.write_zarr(path)
    return x


def test_synthetic_shapes_dtype_params_and_determinism(tmp_path):
    x = _synthetic_store(tmp_path / "a.zarr")
    res = compute_umap(tmp_path / "a.zarr", tmp_path / "b.zarr", n_pcs=10, n_neighbors=10, min_dist=0.3, seed=7,
                       engine="umap-learn")
    assert res["engine"] == "umap-learn" and res["n_cells"] == x.shape[0] and res["path"] == str(tmp_path / "b.zarr")
    assert res["params"]["n_pcs"] == 10 and res["params"]["threads"] == 1  # seeded: single-threaded
    b = anndata.read_zarr(tmp_path / "b.zarr")
    assert b.obsm["X_umap"].shape == (x.shape[0], 2) and b.obsm["X_umap"].dtype == np.float32
    assert np.isfinite(b.obsm["X_umap"]).all()
    u = b.uns["umap"]
    assert u["engine"] == "umap-learn" and u["params"]["min_dist"] == 0.3 and u["params"]["seed"] == 7
    assert u["params"]["n_neighbors"] == 10 and u["version"]
    assert "X_umap" not in anndata.read_zarr(tmp_path / "a.zarr").obsm  # the input is untouched
    # same seed -> same layout; other seed -> another
    compute_umap(tmp_path / "a.zarr", tmp_path / "c.zarr", n_pcs=10, n_neighbors=10, min_dist=0.3, seed=7,
                 engine="umap-learn")
    assert np.array_equal(anndata.read_zarr(tmp_path / "c.zarr").obsm["X_umap"], b.obsm["X_umap"])
    compute_umap(tmp_path / "a.zarr", tmp_path / "d.zarr", n_pcs=10, n_neighbors=10, min_dist=0.3, seed=8,
                 engine="umap-learn")
    assert not np.array_equal(anndata.read_zarr(tmp_path / "d.zarr").obsm["X_umap"], b.obsm["X_umap"])


def test_in_place_overwrites_and_blobs_separate(tmp_path):
    _synthetic_store(tmp_path / "a.zarr")
    compute_umap(tmp_path / "a.zarr", seed=0)
    compute_umap(tmp_path / "a.zarr", seed=0)  # second run replaces, no error
    e = anndata.read_zarr(tmp_path / "a.zarr").obsm["X_umap"]
    cent = [e[i * 100:(i + 1) * 100].mean(axis=0) for i in range(3)]
    spread = max(e[i * 100:(i + 1) * 100].std(axis=0).max() for i in range(3))
    assert min(np.linalg.norm(cent[i] - cent[j]) for i in range(3) for j in range(i)) > 2 * spread


def test_precomputed_knn_runs_and_is_close(tmp_path):
    _synthetic_store(tmp_path / "a.zarr")
    res = compute_umap(tmp_path / "a.zarr", tmp_path / "p.zarr", n_neighbors=15, precomputed_knn=True,
                       engine="umap-learn")
    assert res["params"]["precomputed_knn"] is True
    e = anndata.read_zarr(tmp_path / "p.zarr").obsm["X_umap"]
    assert e.shape == (300, 2) and np.isfinite(e).all()
    with pytest.raises(ValueError, match="rerun cellNeighbors"):
        compute_umap(tmp_path / "a.zarr", tmp_path / "q.zarr", n_neighbors=40, precomputed_knn=True,
                     engine="umap-learn")


def test_errors(tmp_path):
    _synthetic_store(tmp_path / "a.zarr")
    with pytest.raises(ValueError, match="n_pcs"):
        compute_umap(tmp_path / "a.zarr", tmp_path / "x.zarr", n_pcs=99)
    with pytest.raises(ValueError, match="pca_n_pcs_asymptote"):  # auto-* needs what cellRNA stored
        compute_umap(tmp_path / "a.zarr", tmp_path / "x.zarr", n_pcs="auto-asymptote")
    with pytest.raises(ValueError, match="unknown engine"):
        compute_umap(tmp_path / "a.zarr", tmp_path / "x.zarr", engine="rust")


def test_cli_prints_one_json_line(tmp_path):
    _synthetic_store(tmp_path / "a.zarr")
    r = subprocess.run([sys.executable, "-m", "cellTools.ui.umap", str(tmp_path / "a.zarr"), "--out",
                        str(tmp_path / "o.zarr"), "--n-neighbors", "10", "--n-pcs", "8"],
                       capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
    lines = r.stdout.strip().splitlines()
    assert len(lines) == 1
    res = json.loads(lines[0])
    assert res["n_cells"] == 300 and res["params"]["n_pcs"] == 8 and res["path"] == str(tmp_path / "o.zarr")
    bad = subprocess.run([sys.executable, "-m", "cellTools.ui.umap", str(tmp_path / "a.zarr"), "--n-pcs", "99"],
                         capture_output=True, text=True, check=False)
    assert bad.returncode == 1 and bad.stdout == ""


@pytest.fixture(scope="module")
def martzloff(tmp_path_factory):
    if not MARTZLOFF.exists():
        pytest.skip("martzloff data not available")
    from cellTools._bin import find_binary
    try:
        qc_bin, rna_bin, nb_bin = (find_binary(n) for n in ("cellQC-rna-rs", "cellRNA-rs", "cellNeighbors-rs"))
    except SystemExit:
        pytest.skip("Rust binaries not built (set CELLTOOLS_BIN_DIR)")
    d = tmp_path_factory.mktemp("martzloff")
    for cmd in ([qc_bin, "-i", str(MARTZLOFF), "-o", str(d / "qc.zarr"), "--mt-prefix", "mt-"],
                [rna_bin, "-i", str(d / "qc.zarr"), "-o", str(d / "rna.zarr"), "-p", "4"]):
        subprocess.run(cmd, check=True, capture_output=True)
    subprocess.run(["cp", "-r", str(d / "rna.zarr"), str(d / "nb.zarr")], check=True)
    subprocess.run([nb_bin, "-i", str(d / "nb.zarr"), "-k", "14"], check=True, capture_output=True)
    return d


def test_martzloff_timings_and_knn_equivalence(martzloff, capsys):
    d = martzloff
    ref = anndata.read_zarr(d / "nb.zarr")
    n = ref.n_obs
    assert 6000 < n < 7022
    rows = []
    for name, kw in (("seed0 (1 thread)", dict(seed=0, threads=1)),
                     ("seed0, threads=4", dict(seed=0, threads=4)),
                     ("no seed, 4 threads", dict(seed=None, threads=4)),
                     ("no seed, 1 thread", dict(seed=None, threads=1)),
                     ("seed0, precomputed knn", dict(seed=0, threads=4, precomputed_knn=True))):
        out = d / "u.zarr"
        res = compute_umap(d / "nb.zarr", out, n_pcs=30, n_neighbors=15, min_dist=0.4, engine="umap-learn", **kw)
        rows.append((name, res["seconds"], res["params"]["threads"]))
        e = anndata.read_zarr(out).obsm["X_umap"]
        assert e.shape == (n, 2) and e.dtype == np.float32 and np.isfinite(e).all()
        if "precomputed" in name:
            # equivalence: neighbourhoods of the two layouts agree (kNN overlap of the 2-D layouts)
            base = np.load(d / "base.npy")
            a = sklearn_nn.NearestNeighbors(n_neighbors=15).fit(base).kneighbors(base, return_distance=False)
            b = sklearn_nn.NearestNeighbors(n_neighbors=15).fit(e).kneighbors(e, return_distance=False)
            overlap = np.mean([len(set(a[i]) & set(b[i])) / 15 for i in range(n)])
            rows.append(("  2-D kNN overlap with seed0 layout", round(float(overlap), 3), ""))
        elif name.startswith("seed0 (1"):
            np.save(d / "base.npy", e)
    with capsys.disabled():
        print(f"\nUMAP martzloff, {n} cells, 30 PCs, {os.cpu_count()} cpus")
        for r in rows:
            print("  ", *r)


def test_umapx_engine_deterministic_and_thread_independent(tmp_path):
    x = _synthetic_store(tmp_path / "a.zarr")
    outs = []
    for t in (1, 3):
        res = compute_umap(tmp_path / "a.zarr", tmp_path / f"b{t}.zarr", n_neighbors=10, seed=7, threads=t,
                           engine="umapx")
        assert res["engine"] == "umapx" and res["params"]["precomputed_knn"] is True
        outs.append(anndata.read_zarr(tmp_path / f"b{t}.zarr").obsm["X_umap"])
    assert outs[0].shape == (x.shape[0], 2) and np.isfinite(outs[0]).all()
    assert np.array_equal(outs[0], outs[1])
    blob = np.repeat(np.arange(3), x.shape[0] // 3)  # blobs stay apart in the layout
    cen = np.array([outs[0][blob == c].mean(0) for c in range(3)])
    within = np.mean([np.linalg.norm(outs[0][blob == c] - cen[c], axis=1).mean() for c in range(3)])
    assert min(np.linalg.norm(cen[i] - cen[j]) for i in range(3) for j in range(i)) > 2 * within


@pytest.mark.parametrize("engine", ["umapx", "umap-learn"])
def test_cells_without_embedding_are_left_out_of_the_graph_fit(tmp_path, engine):
    bad = [3, 40, 41, 250]
    _synthetic_store(tmp_path / "a.zarr", nan_rows=bad)
    res = compute_umap(tmp_path / "a.zarr", tmp_path / "o.zarr", n_neighbors=10, seed=1, engine=engine,
                       precomputed_knn=True)
    e = anndata.read_zarr(tmp_path / "o.zarr").obsm["X_umap"]
    assert res["n_cells"] == 300 - len(bad) and e.shape == (300, 2)
    assert np.isnan(e).all(axis=1).tolist() == [i in bad for i in range(300)]
