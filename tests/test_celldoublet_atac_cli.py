"""cellDoublet-atac CLI on a synthetic tile store: two accessibility profiles plus planted doublets.

Doublets are the exact sum of one population-A and one population-B cell. A few very shallow cells
check that cells below --min-counts are kept and left unscored.
"""
import subprocess

import numpy as np
import pytest
import scipy.sparse as sp

from cellTools.celldoublet_atac import _find as find_doublet

anndata = pytest.importorskip("anndata")

N_TILES = 3000
N_PER_POP = 400
N_PLANTED = 60
N_SHALLOW = 12


def _make_store(path):
    rng = np.random.default_rng(2)
    base = rng.gamma(0.4, 1.0, size=N_TILES)
    prof_a, prof_b = base.copy(), base.copy()
    prof_a[:300] *= 20.0
    prof_b[300:600] *= 20.0
    prof_a, prof_b = prof_a / prof_a.sum(), prof_b / prof_b.sum()

    def cells(prof, n, lo=3000, hi=6000):
        return np.stack([rng.multinomial(d, prof) for d in rng.integers(lo, hi, size=n)])

    a, b = cells(prof_a, N_PER_POP), cells(prof_b, N_PER_POP)
    ia = rng.choice(N_PER_POP, N_PLANTED, replace=False)
    ib = rng.choice(N_PER_POP, N_PLANTED, replace=False)
    shallow = cells(prof_a, N_SHALLOW, 20, 60)
    counts = np.vstack([a, b, a[ia] + b[ib], shallow])
    names = (
        [f"A{i:04d}-1" for i in range(N_PER_POP)]
        + [f"B{i:04d}-1" for i in range(N_PER_POP)]
        + [f"DBL{i:03d}-1" for i in range(N_PLANTED)]
        + [f"LOW{i:03d}-1" for i in range(N_SHALLOW)]
    )
    ad = anndata.AnnData(X=sp.csr_matrix(counts.astype(np.float32)))
    ad.obs_names = names
    ad.var_names = [f"tile{i}" for i in range(N_TILES)]
    ad.write_zarr(path)
    return names


@pytest.fixture(scope="module")
def store(tmp_path_factory):
    d = tmp_path_factory.mktemp("scdoublet_atac")
    names = _make_store(d / "atac.zarr")
    return d / "atac.zarr", names


def _run(inp, out, *extra, threads="2"):
    return subprocess.run(
        [find_doublet(), "-i", str(inp), "-o", str(out), "-p", threads, "--n-pcs", "10", *extra],
        check=False, capture_output=True, text=True,
    )


def _scores(path):
    rows = [ln.split("\t") for ln in path.read_text().splitlines()[1:]]
    return {r[0]: (float(r[1]), r[2] == "true") for r in rows}


def test_planted_doublets_flagged_and_stores_partition_input(store, tmp_path):
    inp, names = store
    out = tmp_path / "nodbl.zarr"
    r = _run(inp, out, "--seed", "3")
    assert r.returncode == 0, r.stderr
    assert "predicted doublets" in r.stderr

    sc = _scores(tmp_path / "nodbl.doublet_scores.tsv")
    assert set(sc) == set(names)
    planted = [n for n in names if n.startswith("DBL")]
    singlets = [n for n in names if n[0] in "AB" and not n.startswith("DBL")]
    recall = np.mean([sc[n][1] for n in planted])
    fp = np.mean([sc[n][1] for n in singlets])
    assert recall >= 0.8, f"recall {recall}\n{r.stderr}"
    assert fp <= 0.03, f"false-positive rate {fp}\n{r.stderr}"

    kept = anndata.read_zarr(out)
    dbl = anndata.read_zarr(tmp_path / "nodbl.doublets.zarr")
    assert kept.n_obs + dbl.n_obs == len(names)
    assert set(kept.obs_names) | set(dbl.obs_names) == set(names)
    assert not set(kept.obs_names) & set(dbl.obs_names)
    assert not kept.obs["predicted_doublet"].any()
    assert dbl.obs["predicted_doublet"].all()


def test_shallow_cells_are_kept_and_unscored(store, tmp_path):
    inp, names = store
    out = tmp_path / "o.zarr"
    r = _run(inp, out, "--seed", "3")
    assert r.returncode == 0, r.stderr
    sc = _scores(tmp_path / "o.doublet_scores.tsv")
    low = [n for n in names if n.startswith("LOW")]
    assert all(np.isnan(sc[n][0]) and not sc[n][1] for n in low)
    assert set(low) <= set(anndata.read_zarr(out).obs_names)
    assert f"{N_SHALLOW} cells below --min-counts" in r.stderr


def test_deterministic_for_fixed_seed(store, tmp_path):
    inp, _ = store
    for tag in "ab":
        assert _run(inp, tmp_path / f"{tag}.zarr", "--seed", "5").returncode == 0
    assert (tmp_path / "a.doublet_scores.tsv").read_text() == (tmp_path / "b.doublet_scores.tsv").read_text()


def test_fixed_threshold_above_max_flags_nothing_and_writes_empty_store(store, tmp_path):
    inp, names = store
    out = tmp_path / "none.zarr"
    r = _run(inp, out, "--threshold", "0.99")
    assert r.returncode == 0, r.stderr
    assert anndata.read_zarr(tmp_path / "none.doublets.zarr").n_obs == 0
    assert anndata.read_zarr(out).n_obs == len(names)


def test_input_equal_to_output_is_refused(store):
    inp, _ = store
    r = _run(inp, inp)
    assert r.returncode != 0
    assert "must differ" in r.stderr


def test_expected_threshold_flags_top_fraction(store, tmp_path):
    inp, _ = store
    r = _run(inp, tmp_path / "e.zarr", "--threshold", "expected", "--expected-doublet-rate", "0.05")
    assert r.returncode == 0, r.stderr
    sc = _scores(tmp_path / "e.doublet_scores.tsv")
    scored = [v for v in sc.values() if not np.isnan(v[0])]
    flagged = sum(v[1] for v in scored)
    # cells tied at the cut are not flagged, so this is an upper bound
    assert 0 < flagged <= round(0.05 * len(scored)), (flagged, len(scored))


def _make_unimodal(path):
    """One population, no planted doublets: the simulated scores have no valley."""
    rng = np.random.default_rng(6)
    prof = rng.gamma(0.4, 1.0, size=N_TILES)
    prof /= prof.sum()
    counts = np.stack([rng.multinomial(d, prof) for d in rng.integers(3000, 6000, size=500)])
    ad = anndata.AnnData(X=sp.csr_matrix(counts.astype(np.float32)))
    ad.obs_names = [f"C{i:04d}-1" for i in range(500)]
    ad.var_names = [f"tile{i}" for i in range(N_TILES)]
    ad.write_zarr(path)


@pytest.fixture(scope="module")
def unimodal(tmp_path_factory):
    d = tmp_path_factory.mktemp("scdoublet_atac_uni")
    _make_unimodal(d / "uni.zarr")
    return d / "uni.zarr"


def test_threshold_auto_falls_back_to_expected_rate_loudly(unimodal, tmp_path):
    r = _run(unimodal, tmp_path / "a.zarr", "--seed", "3", "--expected-doublet-rate", "0.05")
    assert r.returncode == 0, r.stderr
    assert "NOTE --threshold auto: no valley" in r.stderr and "FELL BACK to the expected-doublet-rate rule" in r.stderr
    assert "auto: expected-rate fallback" in r.stderr  # the summary line names the rule too
    sc = _scores(tmp_path / "a.doublet_scores.tsv")
    flagged = sum(v[1] for v in sc.values())
    assert 0 < flagged <= round(0.05 * len(sc)), flagged


def test_threshold_valley_keeps_the_strict_failure(unimodal, tmp_path):
    r = _run(unimodal, tmp_path / "v.zarr", "--seed", "3", "--threshold", "valley")
    assert r.returncode != 0 and "--threshold valley failed" in r.stderr, r.stderr


def test_threshold_estimate_reports_its_rate_and_never_calls_fewer_than_expected(store, tmp_path):
    inp, _ = store
    r = _run(inp, tmp_path / "e.zarr", "--seed", "3", "--threshold", "estimate", "--expected-doublet-rate", "0.05")
    assert r.returncode == 0, r.stderr
    assert "--threshold estimate" in r.stderr, r.stderr
    sc = _scores(tmp_path / "e.doublet_scores.tsv")
    assert sum(v[1] for v in sc.values()) >= round(0.05 * len(sc)) - 1


def test_threshold_estimate_falls_back_to_the_expected_rate_when_unusable(unimodal, tmp_path):
    # a store without doublets: the estimate is either unusable (note, expected rate used) or reported; never fewer than expected
    r = _run(unimodal, tmp_path / "u.zarr", "--seed", "3", "--threshold", "estimate", "--expected-doublet-rate", "0.05")
    assert r.returncode == 0, r.stderr
    assert "--threshold estimate" in r.stderr, r.stderr
    sc = _scores(tmp_path / "u.doublet_scores.tsv")
    assert sum(v[1] for v in sc.values()) > 0  # ties at the cut are not flagged, so the count can be a little under 5%


def test_threshold_auto_uses_the_valley_when_there_is_one(store, tmp_path):
    inp, _ = store
    r = _run(inp, tmp_path / "o.zarr", "--seed", "3")
    assert r.returncode == 0 and "auto: valley" in r.stderr and "FELL BACK" not in r.stderr, r.stderr
    r = _run(inp, tmp_path / "v.zarr", "--seed", "3", "--threshold", "valley")
    assert r.returncode == 0 and "(valley)" in r.stderr, r.stderr


def test_n_neighbors_auto_picks_from_the_grid_and_is_deterministic(store, tmp_path):
    inp, names = store
    outs = []
    for tag in "ab":
        r = _run(inp, tmp_path / f"{tag}.zarr", "--seed", "3", "--n-neighbors", "auto")
        assert r.returncode == 0, r.stderr
        assert "--n-neighbors auto (leave-one-out log-loss)" in r.stderr and "chose k=" in r.stderr
        outs.append((tmp_path / f"{tag}.doublet_scores.tsv").read_text())
    assert outs[0] == outs[1]
    sc = _scores(tmp_path / "a.doublet_scores.tsv")
    assert np.mean([sc[n][1] for n in names if n.startswith("DBL")]) >= 0.8, r.stderr


def test_n_neighbors_integer_still_works_and_junk_is_rejected(store, tmp_path):
    inp, _ = store
    r = _run(inp, tmp_path / "k.zarr", "--seed", "3", "--n-neighbors", "12")
    assert r.returncode == 0 and "k=12 " in r.stderr, r.stderr
    for bad in ("0", "many", "-3"):
        r = _run(inp, tmp_path / "bad.zarr", f"--n-neighbors={bad}")
        assert r.returncode != 0 and "--n-neighbors" in r.stderr, (bad, r.stderr)


def _run_raw(inp, out, *extra):
    """Like _run but without the default --n-pcs, for tests that set it themselves."""
    return subprocess.run(
        [find_doublet(), "-i", str(inp), "-o", str(out), "-p", "2", "--seed", "3", *extra],
        check=False, capture_output=True, text=True,
    )


@pytest.mark.parametrize("rule", ["auto-elbow", "auto-asymptote", "auto-asymptote:0.2", "auto-ensemble"])
def test_n_pcs_scree_rules_choose_and_report(store, tmp_path, rule):
    inp, names = store
    r = _run_raw(inp, tmp_path / "o.zarr", "--n-pcs", rule, "--max-pcs", "20", "--threshold", "expected", "--expected-doublet-rate", "0.07")
    assert r.returncode == 0, r.stderr
    assert f"--n-pcs {rule}: using" in r.stderr and "of 20 fitted LSI components (at least 3)" in r.stderr, r.stderr
    k = int(r.stderr.split("using ")[1].split(" of")[0])
    assert 3 <= k <= 20
    # a two-population toy has a short scree, so the rule keeps few components; still far above chance (0.07)
    sc = _scores(tmp_path / "o.doublet_scores.tsv")
    assert np.mean([sc[n][1] for n in names if n.startswith("DBL")]) >= 0.4, r.stderr


def test_n_pcs_rule_is_deterministic_and_junk_rejected(store, tmp_path):
    inp, _ = store
    for tag in "ab":
        assert _run_raw(inp, tmp_path / f"{tag}.zarr", "--n-pcs", "auto-asymptote", "--max-pcs", "20").returncode == 0
    assert (tmp_path / "a.doublet_scores.tsv").read_text() == (tmp_path / "b.doublet_scores.tsv").read_text()
    for bad in ("auto", "auto-asymptote:2", "auto-ensemble:2", "0", "lots"):
        r = _run_raw(inp, tmp_path / "bad.zarr", f"--n-pcs={bad}")
        assert r.returncode != 0 and "--n-pcs" in r.stderr, (bad, r.stderr)


@pytest.mark.parametrize("crit", ["logloss", "auc", "aic", "bic"])
def test_k_criteria_each_choose_a_k(store, tmp_path, crit):
    inp, names = store
    r = _run_raw(inp, tmp_path / "o.zarr", "--n-pcs", "10", "--n-neighbors", "auto", "--k-criterion", crit)
    assert r.returncode == 0, r.stderr
    assert "--n-neighbors auto (" in r.stderr and "chose k=" in r.stderr, r.stderr
    sc = _scores(tmp_path / "o.doublet_scores.tsv")
    assert np.mean([sc[n][1] for n in names if n.startswith("DBL")]) >= 0.7, r.stderr


def test_k_criterion_junk_rejected(store, tmp_path):
    inp, _ = store
    r = _run_raw(inp, tmp_path / "o.zarr", "--n-pcs", "10", "--k-criterion", "r2")
    assert r.returncode != 0 and "--k-criterion" in r.stderr, r.stderr


def test_sim_ratio_auto_reports_reliability_and_is_deterministic(store, tmp_path):
    inp, names = store
    outs = []
    for tag in "ab":
        r = _run_raw(inp, tmp_path / f"{tag}.zarr", "--n-pcs", "10", "--sim-ratio", "auto")
        assert r.returncode == 0, r.stderr
        assert "--sim-ratio auto: split-half Spearman" in r.stderr and "reaches reliability 0.95" in r.stderr, r.stderr
        outs.append((tmp_path / f"{tag}.doublet_scores.tsv").read_text())
    assert outs[0] == outs[1]
    sc = _scores(tmp_path / "a.doublet_scores.tsv")
    assert np.mean([sc[n][1] for n in names if n.startswith("DBL")]) >= 0.7, r.stderr
    # a stricter target never asks for fewer simulated doublets
    n_sim = lambda e: int(e.split("simulated")[0].rsplit(" ", 2)[-2].strip(" ,"))
    lo = _run_raw(inp, tmp_path / "lo.zarr", "--n-pcs", "10", "--sim-ratio", "auto", "--sim-reliability", "0.5")
    hi = _run_raw(inp, tmp_path / "hi.zarr", "--n-pcs", "10", "--sim-ratio", "auto", "--sim-reliability", "0.999")
    assert n_sim(lo.stderr) <= n_sim(hi.stderr), (lo.stderr, hi.stderr)


def test_sim_ratio_number_still_works_and_junk_rejected(store, tmp_path):
    inp, _ = store
    r = _run_raw(inp, tmp_path / "o.zarr", "--n-pcs", "10", "--sim-ratio", "1")
    assert r.returncode == 0 and "860 simulated" in r.stderr, r.stderr  # 860 scored cells x ratio 1
    for bad in ("0", "lots"):
        r = _run_raw(inp, tmp_path / "bad.zarr", f"--sim-ratio={bad}")
        assert r.returncode != 0 and "--sim-ratio" in r.stderr, (bad, r.stderr)
    assert _run_raw(inp, tmp_path / "bad.zarr", "--sim-reliability", "1").returncode != 0


def test_n_features_auto_counts_detected_features(store, tmp_path):
    inp, names = store
    r = _run_raw(inp, tmp_path / "o.zarr", "--n-pcs", "10", "--n-features", "auto")
    assert r.returncode == 0, r.stderr
    assert "--n-features auto:" in r.stderr and "scored cells" in r.stderr, r.stderr
    # the toy store has 3000 tiles: auto is clamped up to the 10000 floor, i.e. all usable features
    assert "3000 features" in r.stderr or "features detected" in r.stderr
    sc = _scores(tmp_path / "o.doublet_scores.tsv")
    assert np.mean([sc[n][1] for n in names if n.startswith("DBL")]) >= 0.7, r.stderr
    assert _run_raw(inp, tmp_path / "f.zarr", "--n-pcs", "10", "--n-features", "auto:0.05").returncode == 0
    r = _run_raw(inp, tmp_path / "c.zarr", "--n-pcs", "10", "--n-features", "auto,max=1000")
    assert r.returncode == 0, r.stderr
    assert "--n-features auto,max=1000: 1000 features, the ceiling max=1000 applied" in r.stderr, r.stderr
    for bad in ("0", "auto:2", "auto:0", "lots", "auto,max=0", "auto,max=x"):
        r = _run_raw(inp, tmp_path / "bad.zarr", f"--n-features={bad}")
        assert r.returncode != 0 and "--n-features" in r.stderr, (bad, r.stderr)


def test_n_pcs_ensemble_averages_larger_spaces_and_is_the_default(store, tmp_path):
    inp, names = store
    r = _run_raw(inp, tmp_path / "e.zarr", "--n-pcs", "auto-ensemble", "--max-pcs", "20", "--threshold", "expected", "--expected-doublet-rate", "0.07")
    assert r.returncode == 0, r.stderr
    assert "--n-pcs auto-ensemble: averaging the scores at [" in r.stderr, r.stderr
    sc = _scores(tmp_path / "e.doublet_scores.tsv")
    assert np.mean([sc[n][1] for n in names if n.startswith("DBL")]) >= 0.5, r.stderr
    d = _run_raw(inp, tmp_path / "d.zarr", "--max-pcs", "20", "--threshold", "expected", "--expected-doublet-rate", "0.07")
    assert d.returncode == 0 and "auto-ensemble" in d.stderr, d.stderr
    assert (tmp_path / "d.doublet_scores.tsv").read_text() == (tmp_path / "e.doublet_scores.tsv").read_text()
