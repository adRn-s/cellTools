"""scDoublet-rna CLI on a synthetic store: two well separated populations plus planted doublets.

Builds a 10x-style h5 (population A, population B, and doublets that are the exact sum of one A
and one B cell), runs scRNA-rs to make the store, then scDoublet-rna-rs on it.
"""
import subprocess

import h5py
import numpy as np
import pytest

from cellTools.scdoublet_rna import _find as find_doublet
from cellTools.scrna import _find as find_rna
from rna_qc import run_qc

anndata = pytest.importorskip("anndata")

N_GENES = 400
N_PER_POP = 400
N_PLANTED = 60


def _make_counts():
    rng = np.random.default_rng(1)
    base = rng.gamma(0.5, 1.0, size=N_GENES)
    prof_a, prof_b = base.copy(), base.copy()
    prof_a[:60] *= 25.0  # markers of population A
    prof_b[60:120] *= 25.0  # markers of population B
    prof_a, prof_b = prof_a / prof_a.sum(), prof_b / prof_b.sum()

    def cells(prof, n):
        depth = rng.integers(1500, 3500, size=n)
        return np.stack([rng.multinomial(d, prof) for d in depth])

    a, b = cells(prof_a, N_PER_POP), cells(prof_b, N_PER_POP)
    ia = rng.choice(N_PER_POP, N_PLANTED, replace=False)
    ib = rng.choice(N_PER_POP, N_PLANTED, replace=False)
    dbl = a[ia] + b[ib]
    counts = np.vstack([a, b, dbl])
    names = (
        [f"A{i:04d}-1" for i in range(N_PER_POP)]
        + [f"B{i:04d}-1" for i in range(N_PER_POP)]
        + [f"DBL{i:03d}-1" for i in range(N_PLANTED)]
    )
    return counts, names


def _write_h5(path, counts, names):
    n_cells = counts.shape[0]
    m = counts.T  # genes x cells
    rows, cols = np.nonzero(m)
    order = np.lexsort((rows, cols))
    rows, cols = rows[order], cols[order]
    indptr = np.concatenate([[0], np.cumsum(np.bincount(cols, minlength=n_cells))])
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("data", data=m[rows, cols].astype(np.int32))
        g.create_dataset("indices", data=rows.astype(np.int64))
        g.create_dataset("indptr", data=indptr)
        g.create_dataset("shape", data=np.array([N_GENES, n_cells], dtype=np.int32))
        g.create_dataset("barcodes", data=np.array([n.encode() for n in names]))
        feat = g.create_group("features")
        feat.create_dataset("id", data=np.array([f"ENSG{i:05d}".encode() for i in range(N_GENES)]))
        feat.create_dataset("name", data=np.array([f"G{i}".encode() for i in range(N_GENES)]))
        feat.create_dataset("feature_type", data=np.array([b"Gene Expression"] * N_GENES))


@pytest.fixture(scope="module")
def store(tmp_path_factory):
    d = tmp_path_factory.mktemp("scdoublet")
    counts, names = _make_counts()
    _write_h5(d / "toy.h5", counts, names)
    q = run_qc(d / "toy.h5", d / "toy.qc.tsv", "--min-genes", "50")
    assert q.returncode == 0, q.stderr
    r = subprocess.run(
        [find_rna(), "-i", str(d / "toy.h5"), "-o", str(d / "rna.zarr"), "--qc", str(d / "toy.qc.tsv"),
         "--n-hvg", "200", "--n-pcs", "20", "-p", "2"],
        check=False, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    return d / "rna.zarr", names


def _run(inp, out, *extra, threads="2"):
    return subprocess.run(
        [find_doublet(), "-i", str(inp), "-o", str(out), "-p", threads, *extra],
        check=False, capture_output=True, text=True,
    )


def _scores(path):
    rows = [ln.split("\t") for ln in path.read_text().splitlines()[1:]]
    return {r[0]: (float(r[1]), r[2] == "true") for r in rows}


def test_planted_doublets_flagged_and_stores_partition_input(store, tmp_path):
    inp, names = store
    out = tmp_path / "nodbl.zarr"
    r = _run(inp, out, "--seed", "3", "--n-pcs", "10", "--n-neighbors", "15")
    assert r.returncode == 0, r.stderr
    assert "threshold" in r.stderr and "predicted doublets" in r.stderr

    sc = _scores(tmp_path / "nodbl.doublet_scores.tsv")
    assert set(sc) == set(names)
    planted = [n for n in names if n.startswith("DBL")]
    singlets = [n for n in names if not n.startswith("DBL")]
    recall = np.mean([sc[n][1] for n in planted])
    fp = np.mean([sc[n][1] for n in singlets])
    assert recall >= 0.8, f"recall {recall}\n{r.stderr}"
    assert fp <= 0.03, f"false-positive rate {fp}\n{r.stderr}"

    kept = anndata.read_zarr(out)
    dbl = anndata.read_zarr(tmp_path / "nodbl.doublets.zarr")
    k, d = set(kept.obs_names), set(dbl.obs_names)
    assert not (k & d)
    assert k | d == set(inp_names(inp))
    assert len(k) + len(d) == len(names)
    for ad in (kept, dbl):
        assert {"doublet_score", "predicted_doublet"} <= set(ad.obs.columns)
        assert ad.var_names.equals(kept.var_names)
        assert ad.X.shape[1] == kept.X.shape[1]
        assert "counts" in ad.layers and "X_pca" in ad.obsm
    assert not kept.obs["predicted_doublet"].any()
    assert dbl.obs["predicted_doublet"].all()
    assert d == {n for n, (_, p) in sc.items() if p}
    # scores in the stores match the TSV
    for ad in (kept, dbl):
        for n, s in zip(ad.obs_names, ad.obs["doublet_score"]):
            assert abs(sc[n][0] - s) < 1e-12


def inp_names(path):
    return list(anndata.read_zarr(path).obs_names)


def test_same_seed_is_identical(store, tmp_path):
    inp, _ = store
    for tag in "ab":
        assert _run(inp, tmp_path / f"{tag}.zarr", "--seed", "5").returncode == 0
    assert (tmp_path / "a.doublet_scores.tsv").read_bytes() == (tmp_path / "b.doublet_scores.tsv").read_bytes()
    a, b = anndata.read_zarr(tmp_path / "a.zarr"), anndata.read_zarr(tmp_path / "b.zarr")
    assert list(a.obs_names) == list(b.obs_names)
    assert np.array_equal(a.obs["doublet_score"], b.obs["doublet_score"])


def test_bad_threshold_rejected(store, tmp_path):
    inp, _ = store
    r = _run(inp, tmp_path / "x.zarr", "--threshold", "bogus")
    assert r.returncode != 0
    assert "--threshold" in r.stderr
    assert not (tmp_path / "x.zarr").exists()


def test_numeric_threshold_above_all_scores_gives_empty_doublet_store(store, tmp_path):
    inp, names = store
    out = tmp_path / "all.zarr"
    r = _run(inp, out, "--threshold", "5")
    assert r.returncode == 0, r.stderr
    assert "zero cells" in r.stderr
    kept = anndata.read_zarr(out)
    dbl = anndata.read_zarr(tmp_path / "all.doublets.zarr")
    assert kept.n_obs == len(names)
    assert dbl.n_obs == 0 and dbl.n_vars == kept.n_vars
    assert {"doublet_score", "predicted_doublet"} <= set(dbl.obs.columns)


def test_help_documents_rates():
    r = subprocess.run([find_doublet(), "--help"], capture_output=True, text=True, check=False)
    assert r.returncode == 0
    assert "--expected-doublet-rate" in r.stdout and "--sim-ratio" in r.stdout


def test_input_graphs_are_not_carried_over(store, tmp_path):
    """A store that went through scNeighbors (non-canonical obsp) still works; obsp is dropped."""
    import shutil

    from cellTools._bin import find_binary

    inp, names = store
    withg = tmp_path / "withg.zarr"
    shutil.copytree(inp, withg)
    r = subprocess.run([find_binary("scNeighbors-rs"), "-i", str(withg), "-k", "10", "-p", "2"],
                       check=False, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    out = tmp_path / "o.zarr"
    r = _run(withg, out, "--seed", "3")
    assert r.returncode == 0, r.stderr
    assert "obsp" in r.stderr
    kept = anndata.read_zarr(out)
    assert len(kept.obsp) == 0 and kept.n_obs + anndata.read_zarr(tmp_path / "o.doublets.zarr").n_obs == len(names)


def test_hvg_reselection_with_store_parameters_reproduces_store_scores(store, tmp_path):
    inp, names = store
    a = _run(inp, tmp_path / "a.zarr", "--seed", "3", "--threshold", "0.3")
    b = _run(inp, tmp_path / "b.zarr", "--seed", "3", "--threshold", "0.3", "--n-hvg", "200", "--hvg-preset", "seurat_v3")
    assert a.returncode == 0 and b.returncode == 0, a.stderr + b.stderr
    assert "re-selected 200 HVGs with loess_variance" in b.stderr
    sa = _scores(tmp_path / "a.doublet_scores.tsv")
    sb = _scores(tmp_path / "b.doublet_scores.tsv")
    assert sa == sb


def test_hvg_reselection_with_other_method_runs_and_bad_flags_fail(store, tmp_path):
    inp, _ = store
    r = _run(inp, tmp_path / "c.zarr", "--seed", "3", "--threshold", "0.3", "--n-hvg", "150", "--hvg-preset", "pearson_residuals")
    assert r.returncode == 0, r.stderr
    assert "re-selected 150 HVGs with pearson_residuals" in r.stderr
    bad = _run(inp, tmp_path / "d.zarr", "--hvg-theta", "5")
    assert bad.returncode != 0 and "does not apply" in bad.stderr


@pytest.fixture(scope="module")
def unimodal_store(tmp_path_factory):
    """One population, no planted doublets: the simulated scores have no valley."""
    d = tmp_path_factory.mktemp("scdoublet_rna_uni")
    rng = np.random.default_rng(5)
    prof = rng.gamma(0.5, 1.0, size=N_GENES)
    prof /= prof.sum()
    counts = np.stack([rng.multinomial(int(t), prof) for t in rng.integers(1500, 3500, size=500)])
    names = [f"C{i:04d}-1" for i in range(500)]
    _write_h5(d / "uni.h5", counts, names)
    q = run_qc(d / "uni.h5", d / "uni.qc.tsv", "--min-genes", "50")
    assert q.returncode == 0, q.stderr
    r = subprocess.run(
        [find_rna(), "-i", str(d / "uni.h5"), "-o", str(d / "uni.zarr"), "--qc", str(d / "uni.qc.tsv"),
         "--n-hvg", "200", "--n-pcs", "20", "-p", "2"],
        check=False, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    return d / "uni.zarr"


def test_threshold_auto_falls_back_and_valley_fails_when_unimodal(unimodal_store, tmp_path):
    r = _run(unimodal_store, tmp_path / "a.zarr", "--seed", "3", "--n-pcs", "10", "--n-neighbors", "11", "--expected-doublet-rate", "0.05")
    assert r.returncode == 0, r.stderr
    assert "NOTE --threshold auto: no valley" in r.stderr and "FELL BACK" in r.stderr
    assert "auto: expected-rate fallback" in r.stderr
    sc = _scores(tmp_path / "a.doublet_scores.tsv")
    assert 0 < sum(v[1] for v in sc.values()) <= round(0.05 * len(sc))
    r = _run(unimodal_store, tmp_path / "v.zarr", "--seed", "3", "--threshold", "valley")
    assert r.returncode != 0 and "--threshold valley failed" in r.stderr, r.stderr


def test_n_neighbors_auto_is_deterministic_and_integer_works(store, tmp_path):
    inp, names = store
    runs = []
    for tag in "ab":
        r = _run(inp, tmp_path / f"{tag}.zarr", "--seed", "3", "--n-pcs", "10", "--n-neighbors", "auto")
        assert r.returncode == 0, r.stderr
        assert "--n-neighbors auto (" in r.stderr and "chose k=" in r.stderr
        runs.append((tmp_path / f"{tag}.doublet_scores.tsv").read_text())
    assert runs[0] == runs[1]
    sc = _scores(tmp_path / "a.doublet_scores.tsv")
    assert np.mean([sc[n][1] for n in names if n.startswith("DBL")]) >= 0.7
    assert _run(inp, tmp_path / "k.zarr", "--seed", "3", "--n-neighbors", "15").returncode == 0
    assert _run(inp, tmp_path / "bad.zarr", "--n-neighbors", "lots").returncode != 0


def test_rna_n_pcs_asymptote_sim_ratio_auto_and_k_criterion(store, tmp_path):
    inp, names = store
    r = _run(inp, tmp_path / "a.zarr", "--seed", "3", "--n-pcs", "auto-asymptote", "--max-pcs", "30",
             "--sim-ratio", "auto", "--n-neighbors", "auto", "--k-criterion", "logloss")
    assert r.returncode == 0, r.stderr
    assert "--n-pcs auto-asymptote: using" in r.stderr
    assert "--sim-ratio auto: split-half Spearman" in r.stderr
    assert "--n-neighbors auto (leave-one-out log-loss)" in r.stderr
    sc = _scores(tmp_path / "a.doublet_scores.tsv")
    # the scree of a two-population toy is short (3 PCs kept), so a little below the 30-PC recall
    assert np.mean([sc[n][1] for n in names if n.startswith("DBL")]) >= 0.6, r.stderr
    r2 = _run(inp, tmp_path / "b.zarr", "--seed", "3", "--n-pcs", "auto-asymptote", "--max-pcs", "30",
              "--sim-ratio", "auto", "--n-neighbors", "auto", "--k-criterion", "logloss")
    assert (tmp_path / "a.doublet_scores.tsv").read_text() == (tmp_path / "b.doublet_scores.tsv").read_text()
    for bad in (["--sim-ratio", "0"], ["--sim-ratio", "x"], ["--k-criterion", "r2"], ["--n-pcs", "auto-asymptote:5"]):
        assert _run(inp, tmp_path / "bad.zarr", *bad).returncode != 0, bad


def test_rna_n_pcs_ensemble_averages_larger_spaces_and_is_the_default(store, tmp_path):
    inp, names = store
    r = _run(inp, tmp_path / "e.zarr", "--seed", "3", "--n-pcs", "auto-ensemble", "--max-pcs", "20", "--n-neighbors", "15")
    assert r.returncode == 0, r.stderr
    assert "--n-pcs auto-ensemble: using" in r.stderr and "--n-pcs auto-ensemble: averaging the scores at [" in r.stderr, r.stderr
    sc = _scores(tmp_path / "e.doublet_scores.tsv")
    assert np.mean([sc[n][1] for n in names if n.startswith("DBL")]) >= 0.6, r.stderr
    d = _run(inp, tmp_path / "d.zarr", "--seed", "3", "--max-pcs", "20", "--n-neighbors", "15")
    assert d.returncode == 0 and "auto-ensemble" in d.stderr, d.stderr
    assert (tmp_path / "d.doublet_scores.tsv").read_text() == (tmp_path / "e.doublet_scores.tsv").read_text()
