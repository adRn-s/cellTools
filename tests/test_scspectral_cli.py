"""scSpectral-rs behaviour on a synthetic two-cluster ATAC store.

Two planted clusters use disjoint tile blocks plus a shared background block, so the
embedding has distinct, non-degenerate leading eigenvalues.
"""
import shutil
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pytest
import scipy.sparse as sp
import zarr
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score

N_PER = 100
N_TILES = 320  # 0-149 cluster A, 150-299 cluster B, 300-319 shared background
ROOT = Path(__file__).resolve().parents[1]


def _bin():
    exe = ROOT / "rust" / "target" / "release" / "scSpectral-rs"
    if not exe.exists():
        exe2 = shutil.which("scSpectral-rs")
        if exe2 is None:
            pytest.skip("scSpectral-rs not built (cargo build --release --manifest-path rust/Cargo.toml)")
        return exe2
    return str(exe)


def _counts(seed=0):
    rng = np.random.default_rng(seed)
    n = 2 * N_PER
    x = np.zeros((n, N_TILES), dtype=np.float32)
    x[:N_PER, :150] = rng.poisson(3.0, (N_PER, 150))
    x[N_PER:, 150:300] = rng.poisson(3.0, (N_PER, 150))
    x[:, 300:] = rng.poisson(0.3, (n, 20))
    truth = np.array(["A"] * N_PER + ["B"] * N_PER)
    return x, truth


def _store(path, x, *, n_frag=None, tsse=None, drop_tsse=False):
    n = x.shape[0]
    a = ad.AnnData(X=sp.csr_matrix(x))
    a.obs_names = [f"c{i}" for i in range(n)]
    a.obs["n_fragments"] = np.full(n, 5000.0) if n_frag is None else n_frag
    if not drop_tsse:
        a.obs["TSS_enrichment"] = np.full(n, 10.0) if tsse is None else tsse
    a.write_zarr(str(path))
    return path


def _read(path):
    # Rust writes do not refresh consolidated metadata, so read the raw hierarchy.
    return ad.read_zarr(zarr.open_group(str(path), mode="r", use_consolidated=False))


def _run(path, *args):
    return subprocess.run(
        [_bin(), "-i", str(path), *args], capture_output=True, text=True, check=False
    )


@pytest.fixture
def store(tmp_path):
    x, truth = _counts()
    return _store(tmp_path / "atac.zarr", x), truth


def test_embedding_shape_dtype_and_eigen_outputs(store, tmp_path):
    p, _ = store
    r = _run(p, "--n-features", "300", "--n-comps", "5")
    assert r.returncode == 0, r.stderr
    a = _read(p)
    emb = a.obsm["X_spectral"]
    eig = np.asarray(a.uns["spectral_eigenvalue"])
    assert emb.shape[0] == 2 * N_PER
    assert emb.dtype == np.float64
    assert emb.shape[1] == len(eig) == 2  # only the two planted blocks have positive eigenvalues
    assert not np.isnan(emb).any()

    rows = (p.with_suffix(".spectral.tsv")).read_text().splitlines()
    assert rows[0] == "component\teigenvalue\tgap"
    assert len(rows) == 1 + len(eig)
    gaps = [float(r.split("\t")[2]) for r in rows[1:]]
    assert gaps[-1] == pytest.approx(eig[-1], abs=1e-6)  # last gap is against zero
    assert "2 components" in r.stderr


def test_eigenvalues_descending_positive_and_capped_by_n_comps(store):
    p, _ = store
    r = _run(p, "--n-features", "300", "--n-comps", "1")
    assert r.returncode == 0, r.stderr
    a = _read(p)
    assert a.obsm["X_spectral"].shape[1] == 1
    eig = np.asarray(a.uns["spectral_eigenvalue"])
    assert eig.shape == (1,) and eig[0] > 0


def test_planted_clusters_recovered_from_embedding(store):
    p, truth = store
    assert _run(p, "--n-features", "300", "--n-comps", "5").returncode == 0
    emb = _read(p).obsm["X_spectral"]
    labels = KMeans(n_clusters=2, n_init=10, random_state=0).fit_predict(emb)
    assert adjusted_rand_score(truth, labels) == pytest.approx(1.0)


def test_components_stable_across_seeds(store, tmp_path):
    # Eigenvector signs are arbitrary, so compare |correlation| per component across seeds.
    p, _ = store
    x, _ = _counts()
    q = _store(tmp_path / "seed1.zarr", x)
    assert _run(p, "--n-features", "300", "--n-comps", "2", "--seed", "0").returncode == 0
    assert _run(q, "--n-features", "300", "--n-comps", "2", "--seed", "1").returncode == 0
    e0 = _read(p).obsm["X_spectral"]
    e1 = _read(q).obsm["X_spectral"]
    for c in range(e0.shape[1]):
        assert abs(np.corrcoef(e0[:, c], e1[:, c])[0, 1]) > 0.99


def test_deterministic_across_runs_and_thread_counts(store, tmp_path):
    p, _ = store
    x, _ = _counts()
    q = _store(tmp_path / "t4.zarr", x)
    assert _run(p, "--n-features", "300", "-p", "1").returncode == 0
    assert _run(q, "--n-features", "300", "-p", "4").returncode == 0
    np.testing.assert_array_equal(_read(p).obsm["X_spectral"], _read(q).obsm["X_spectral"])


def test_failed_qc_cells_get_nan_rows(tmp_path):
    x, _ = _counts()
    tsse = np.full(2 * N_PER, 10.0)
    tsse[-10:] = 1.0  # below --min-tsse default 5
    p = _store(tmp_path / "qc.zarr", x, tsse=tsse)
    r = _run(p, "--n-features", "300", "--n-comps", "5")
    assert r.returncode == 0, r.stderr
    emb = _read(p).obsm["X_spectral"]
    assert np.isnan(emb[-10:]).all()
    assert not np.isnan(emb[:-10]).any()
    assert "190 of 200 cells pass QC" in r.stderr
    pass_qc = _read(p).obs["pass_qc"].to_numpy()
    assert pass_qc.dtype == bool
    assert not pass_qc[-10:].any() and pass_qc[:-10].all()


def test_no_cells_passing_qc_fails(store):
    p, _ = store
    r = _run(p, "--min-fragments", "1e9")
    assert r.returncode == 1
    assert "no cells pass QC" in r.stderr


def test_missing_obs_column_fails_with_hint(tmp_path):
    x, _ = _counts()
    p = _store(tmp_path / "noqc.zarr", x, drop_tsse=True)
    r = _run(p)
    assert r.returncode == 1
    assert "missing obs column 'TSS_enrichment'" in r.stderr


def test_missing_input_fails(tmp_path):
    r = _run(tmp_path / "absent.zarr")
    assert r.returncode == 1
    assert "scSpectral:" in r.stderr


def test_non_numeric_arg_rejected(store):
    p, _ = store
    r = subprocess.run(
        [_bin(), "-i", str(p), "--n-comps", "many"], capture_output=True, text=True, check=False
    )
    assert r.returncode == 2
    assert "invalid value" in r.stderr


def test_auto_thresholds_pass_all_default_cells(store):
    """--min-fragments auto/--min-tsse auto: constant metrics -> bound below value, all cells pass."""
    p, _ = store
    r = _run(p, "--n-features", "300", "--n-comps", "5", "--min-fragments", "auto", "--min-tsse", "auto")
    assert r.returncode == 0, r.stderr
    assert "auto min_fragments" in r.stderr and "auto min_tsse" in r.stderr
    assert "200 of 200 cells pass QC" in r.stderr


def test_auto_thresholds_drop_low_outliers(tmp_path):
    """n_fragments lognormal bulk with 5 extreme low outliers: MAD bound sits in the bulk, above the outliers."""
    x, _ = _counts()
    rng = np.random.default_rng(1)
    n_frag = rng.lognormal(8.5, 0.3, 2 * N_PER)  # bulk around ~5k
    n_frag[:5] = 10.0
    p = _store(tmp_path / "auto.zarr", x, n_frag=n_frag)
    r = _run(p, "--min-fragments", "auto", "--n-comps", "5")
    assert r.returncode == 0, r.stderr
    assert "195 of 200 cells pass QC" in r.stderr
    emb = _read(p).obsm["X_spectral"]
    assert np.isnan(emb[:5]).all()
    assert not np.isnan(emb[5:]).any()


def test_invalid_threshold_rejected(store):
    p, _ = store
    r = _run(p, "--min-tsse", "bogus")
    assert r.returncode == 1
    assert "invalid --min-tsse" in r.stderr


def test_n_features_auto_prints_choice_and_clamps(store):
    p, truth = store
    r = _run(p, "--n-features", "auto", "--n-comps", "5")
    assert r.returncode == 0, r.stderr
    # 320 tiles: far below the 10000 floor, so the clamp gives 10000 and every nonzero tile is kept
    assert "--n-features auto: 10000 features detected in >= 0.50% of the 200 cells passing QC" in r.stderr
    # the fixed default (50000) keeps the same tiles on a store this small
    assert "cells pass QC, 318 features" in r.stderr


def test_n_features_auto_fraction_and_matches_fixed_when_clamped(store, tmp_path):
    p, _ = store
    x, _ = _counts()
    q = _store(tmp_path / "b.zarr", x)
    r1 = _run(p, "--n-features", "auto:0.1", "--n-comps", "5")
    r2 = _run(q, "--n-features", "10000", "--n-comps", "5")
    assert r1.returncode == 0 and r2.returncode == 0, r1.stderr + r2.stderr
    assert "10.00% of the 200" in r1.stderr
    assert np.allclose(_read(p).obsm["X_spectral"], _read(q).obsm["X_spectral"])


def test_n_features_fixed_prints_no_auto_line(store):
    p, _ = store
    r = _run(p, "--n-features", "300", "--n-comps", "5")
    assert r.returncode == 0, r.stderr
    assert "--n-features" not in r.stderr


def test_n_features_auto_max_caps_and_reports(store, tmp_path):
    p, _ = store
    x, _ = _counts()
    q = _store(tmp_path / "b.zarr", x)
    # 318 usable tiles: the 10000 floor gives all of them, a ceiling of 100 keeps the 100 most-counted
    r1 = _run(p, "--n-features", "auto,max=100", "--n-comps", "5")
    r2 = _run(q, "--n-features", "100", "--n-comps", "5")
    assert r1.returncode == 0 and r2.returncode == 0, r1.stderr + r2.stderr
    assert "--n-features auto,max=100: 100 features, the ceiling max=100 applied" in r1.stderr
    assert "gave 10000" in r1.stderr and "cells pass QC, 100 features" in r1.stderr
    assert np.allclose(_read(p).obsm["X_spectral"], _read(q).obsm["X_spectral"])


def test_n_features_auto_max_not_reached_prints_plain_rule(store):
    p, _ = store
    r = _run(p, "--n-features", "auto:0.1,max=500000", "--n-comps", "5")
    assert r.returncode == 0, r.stderr
    assert "10000 features detected in >= 10.00% of the 200 cells passing QC; ceiling max=500000 not reached" in r.stderr
    assert "cells pass QC, 318 features" in r.stderr


@pytest.mark.parametrize("bad", ["0", "auto:0", "auto:1", "auto:abc", "many", "auto,max=0", "auto,max=", "auto,min=5", "300,max=5"])
def test_n_features_invalid_rejected(store, bad):
    p, _ = store
    r = _run(p, "--n-features", bad)
    assert r.returncode != 0
    assert "--n-features" in r.stderr
