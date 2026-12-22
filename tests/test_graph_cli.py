"""Behaviour tests for cellNeighbors / cellCluster / cellEval / cellWNN on a synthetic two-blob store."""
import shutil
import subprocess

import anndata as ad
import numpy as np
import pytest
import scipy.sparse as sp
import zarr
from sklearn.metrics import adjusted_rand_score, silhouette_score

N = 300  # cells per blob


def _bin(name):
    exe = shutil.which(name)
    if exe is None:
        pytest.skip(f"{name} not on PATH (uv pip install -e . and cargo build --release)")
    return exe


def _read(path):
    return ad.read_zarr(zarr.open_group(str(path), mode="r", use_consolidated=False))


def _store(path, reps, truth):
    names = [f"c{i}" for i in range(len(truth))]
    a = ad.AnnData(X=sp.csr_matrix((len(names), 1), dtype=np.float32))
    a.obs_names = names
    a.obs["truth"] = truth
    for k, v in reps.items():
        a.obsm[k] = v
    a.write_zarr(str(path))


@pytest.fixture
def blobs(tmp_path):
    rng = np.random.default_rng(0)
    truth = np.array(["a"] * N + ["b"] * N)
    centers = np.zeros((2 * N, 10))
    centers[N:, 0] = 8.0
    x = centers + rng.normal(size=(2 * N, 10))
    p = tmp_path / "blobs.zarr"
    _store(p, {"X_pca": x}, truth)
    return p, x, truth


def test_neighbors_cluster_eval_recover_blobs(blobs):
    p, x, truth = blobs
    subprocess.run([_bin("cellNeighbors"), "-i", str(p), "-k", "15"], check=True)
    subprocess.run([_bin("cellCluster"), "-i", str(p), "--resolution", "0.02", "--seed", "0"], check=True)
    out = subprocess.run(
        [_bin("cellEval"), "-i", str(p), "--labels", "leiden", "--reference", "truth"],
        check=True, capture_output=True, text=True,
    ).stdout
    m = {r.split("\t")[0]: r.split("\t")[1] for r in out.strip().splitlines()[1:]}
    a = _read(p)
    assert m["n_clusters"] == "2"
    assert float(m["silhouette"]) == pytest.approx(silhouette_score(x, a.obs["leiden"]), abs=1e-3)
    assert float(m["ari"]) == pytest.approx(adjusted_rand_score(truth, a.obs["leiden"]), abs=1e-4)
    assert float(m["ari"]) > 0.99


def test_writers_leave_store_readable_by_plain_read_zarr(blobs):
    # anndata.write_zarr stores consolidated metadata; zarr 3 readers trust it, so keys added by the
    # Rust writers vanish unless the stale block is dropped.
    p, _, _ = blobs
    subprocess.run([_bin("cellNeighbors"), "-i", str(p), "-k", "15"], check=True)
    subprocess.run([_bin("cellCluster"), "-i", str(p), "--resolution", "0.02", "--seed", "0"], check=True)
    a = ad.read_zarr(str(p))
    assert "neighbors_connectivities" in a.obsp and "neighbors_distances" in a.obsp
    assert "leiden" in a.obs


def test_cluster_unweighted_ignores_edge_weights(tmp_path):
    # two 20-cell cliques (weight 1) joined by every cross edge at weight 0.001.
    # Weighted: two clusters. Unweighted: a complete graph, where no split has positive modularity gain.
    n = 20
    w = np.full((2 * n, 2 * n), 0.001)
    w[:n, :n] = 1.0
    w[n:, n:] = 1.0
    np.fill_diagonal(w, 0.0)
    p = tmp_path / "g.zarr"
    a = ad.AnnData(X=sp.csr_matrix((2 * n, 1), dtype=np.float32))
    a.obs_names = [f"c{i}" for i in range(2 * n)]
    a.obsp["g_connectivities"] = sp.csr_matrix(w.astype(np.float32))
    a.write_zarr(str(p))
    base = [_bin("cellCluster"), "-i", str(p), "--graph", "g", "--seed", "0"]
    subprocess.run([*base, "--key-added", "wtd"], check=True)
    subprocess.run([*base, "--key-added", "unw", "--unweighted"], check=True)
    g = _read(p)
    assert g.obs["wtd"].nunique() == 2
    assert g.obs["unw"].nunique() == 1


def test_neighbors_skips_nan_rows(blobs):
    p, x, _ = blobs
    a = _read(p)
    x = x.copy()
    x[:10] = np.nan
    a.obsm["X_pca"] = x
    shutil.rmtree(p)
    a.write_zarr(str(p))
    subprocess.run([_bin("cellNeighbors"), "-i", str(p), "-k", "15"], check=True)
    g = _read(p).obsp["neighbors_connectivities"].tocsr()
    assert np.diff(g.indptr)[:10].sum() == 0  # NaN cells have no edges
    assert not np.isin(g.indices, np.arange(10)).any()  # and nobody links to them


def test_eval_rejects_single_cluster(blobs):
    p, _, _ = blobs
    a = _read(p)
    a.obs["one"] = "x"
    shutil.rmtree(p)
    a.write_zarr(str(p))
    r = subprocess.run([_bin("cellEval"), "-i", str(p), "--labels", "one"], capture_output=True, text=True, check=False)
    assert r.returncode != 0
    assert "at least 2 clusters" in r.stderr


def test_wnn_downweights_noise_modality(tmp_path):
    """Modality 1 separates the blobs, modality 2 is pure noise -> weight on modality 1 wins."""
    rng = np.random.default_rng(1)
    truth = np.array(["a"] * 250 + ["b"] * 250)
    sig = rng.normal(size=(500, 10))
    sig[:250, 0] -= 8.0  # blobs on opposite sides of the origin so they stay separable after per-cell L2 norm
    sig[250:, 0] += 8.0
    noise = rng.normal(size=(500, 10))
    _store(tmp_path / "m1.zarr", {"X_pca": sig}, truth)
    _store(tmp_path / "m2.zarr", {"X_spectral": noise}, truth)
    out = tmp_path / "wnn.zarr"
    subprocess.run(
        [_bin("cellWNN"), "--input1", str(tmp_path / "m1.zarr"), "--input2", str(tmp_path / "m2.zarr"),
         "-o", str(out), "--n-multineighbors", "100"],
        check=True,
    )
    w = _read(out)
    assert w.n_obs == 500
    assert w.obs["rna_weight"].mean() > w.obs["atac_weight"].mean()
    assert np.allclose(w.obs["rna_weight"] + w.obs["atac_weight"], 1.0)
    subprocess.run([_bin("cellCluster"), "-i", str(out), "--graph", "wnn_connectivities", "--key-added", "wnn", "--resolution", "0.02", "--seed", "0"], check=True)
    assert adjusted_rand_score(truth, _read(out).obs["wnn"]) > 0.95
def test_cluster_hierarchical_and_sweep(blobs):
    p, _, _ = blobs
    subprocess.run([_bin("cellNeighbors"), "-i", str(p), "-k", "15"], check=True)
    res_sweep = subprocess.run(
        [_bin("cellCluster"), "-i", str(p), "--mode", "sweep", "--resolution-min", "0.1", "--resolution-max", "0.5", "--resolution-step", "0.2"],
        check=True, capture_output=True, text=True,
    ).stdout
    assert "resolution" in res_sweep
    assert "modularity" in res_sweep
    lines = res_sweep.strip().splitlines()
    assert len(lines) >= 3

    subprocess.run([_bin("cellCluster"), "-i", str(p), "--mode", "hierarchical", "--key-added", "hier", "--min-cluster-size", "10"], check=True)
    a = _read(p)
    assert "hier" in a.obs
    assert "hierarchy" in a.uns

def test_cluster_resolution_auto(blobs):
    p, _, truth = blobs
    subprocess.run([_bin("cellNeighbors"), "-i", str(p), "-k", "15"], check=True)
    r = subprocess.run([_bin("cellCluster"), "-i", str(p), "--resolution", "auto", "--key-added", "auto"],
                       check=True, capture_output=True, text=True)
    assert "ari_mean" in r.stderr and "\t*" in r.stderr and "chose" in r.stderr
    a = _read(p)
    assert a.obs["auto"].nunique() == 2
    assert adjusted_rand_score(truth, a.obs["auto"]) > 0.99
    # explicit numbers and bad values keep working
    subprocess.run([_bin("cellCluster"), "-i", str(p), "--resolution", "0.5"], check=True)
    bad = subprocess.run([_bin("cellCluster"), "-i", str(p), "--resolution", "fast"], capture_output=True, text=True, check=False)
    assert bad.returncode != 0 and "auto" in bad.stderr
    bad = subprocess.run([_bin("cellCluster"), "-i", str(p), "--resolution", "auto", "--mode", "sweep"], capture_output=True, text=True, check=False)
    assert bad.returncode != 0


def test_eval_extended_metrics(blobs):
    p, _, _ = blobs
    subprocess.run([_bin("cellNeighbors"), "-i", str(p), "-k", "15"], check=True)
    subprocess.run([_bin("cellCluster"), "-i", str(p), "--resolution", "0.02", "--seed", "0"], check=True)
    out = subprocess.run(
        [_bin("cellEval"), "-i", str(p), "--labels", "leiden", "--metrics", "silhouette,ari,nmi,modularity,db,ch", "--reference", "truth"],
        check=True, capture_output=True, text=True,
    ).stdout
    m = {r.split("\t")[0]: r.split("\t")[1] for r in out.strip().splitlines()[1:] if "\t" in r}
    assert "silhouette" in m
    assert "ari" in m
    assert "nmi" in m
    assert "modularity" in m
    assert "db" in m
    assert "ch" in m


def test_neighbors_k_auto_reports_scrublet_rule(blobs):
    """-k auto = round(0.5 sqrt(n)) non-self neighbours (n=600 -> 12), said on stderr."""
    p, _, _ = blobs
    r = subprocess.run([_bin("cellNeighbors"), "-i", str(p), "-k", "auto"], check=True, capture_output=True, text=True)
    assert "-k auto -> k=12 non-self neighbours (scanpy n_neighbors=13)" in r.stderr
    d = _read(p).obsp["neighbors_distances"]
    assert np.all(np.diff(d.indptr) == 13)  # self + 12


def test_neighbors_k_auto_floor_and_bad_values(tmp_path):
    rng = np.random.default_rng(3)
    p = tmp_path / "tiny.zarr"
    _store(p, {"X_pca": rng.normal(size=(60, 5))}, np.array(["a"] * 60))
    r = subprocess.run([_bin("cellNeighbors"), "-i", str(p), "-k", "auto"], check=True, capture_output=True, text=True)
    assert "k=5 non-self" in r.stderr  # round(0.5 sqrt(60)) = 4, floored at 5
    for bad in ("0", "fifteen"):
        r = subprocess.run([_bin("cellNeighbors"), "-i", str(p), "-k", bad], capture_output=True, text=True, check=False)
        assert r.returncode != 0 and "positive integer or 'auto'" in r.stderr


def test_wnn_k_auto_matches_fixed_k(tmp_path):
    rng = np.random.default_rng(1)
    truth = np.array(["a"] * 250 + ["b"] * 250)
    x1, x2 = rng.normal(size=(500, 10)), rng.normal(size=(500, 10))
    x1[:250, 0] -= 8.0
    x1[250:, 0] += 8.0
    _store(tmp_path / "m1.zarr", {"X_pca": x1}, truth)
    _store(tmp_path / "m2.zarr", {"X_spectral": x2}, truth)
    base = [_bin("cellWNN"), "--input1", str(tmp_path / "m1.zarr"), "--input2", str(tmp_path / "m2.zarr"),
            "--n-multineighbors", "100"]
    r = subprocess.run([*base, "-o", str(tmp_path / "auto.zarr"), "-k", "auto"], check=True, capture_output=True, text=True)
    assert "-k auto -> k=11 neighbours per cell" in r.stderr  # round(0.5 sqrt(500)) = 11
    subprocess.run([*base, "-o", str(tmp_path / "fixed.zarr"), "-k", "11"], check=True, capture_output=True)
    a, b = _read(tmp_path / "auto.zarr").obsp["wnn_connectivities"], _read(tmp_path / "fixed.zarr").obsp["wnn_connectivities"]
    assert (a != b).nnz == 0
