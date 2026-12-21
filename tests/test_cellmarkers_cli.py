"""cellMarkers-rs: statistic against scipy/scanpy, filters, sets, multiple testing, outputs, martzloff chain."""
import csv
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cellTools._bin import find_binary

pytest.importorskip("anndata")
import anndata as ad  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from scipy import stats  # noqa: E402

_MARTZLOFF_REL = ("data/martzloff/resources/raw_data/counts_EU056361/"
                  "SCF-GFP_mouse_digest_cells/outs/filtered_feature_bc_matrix.h5")
MARTZLOFF = next((p for p in (Path(__file__).resolve().parents[1] / _MARTZLOFF_REL,
                              Path.home() / "bioinfo/cellTools" / _MARTZLOFF_REL) if p.is_file()),
                 Path(__file__).resolve().parents[1] / _MARTZLOFF_REL)
CAVEAT = ("p-values treat every cell as an independent sample, and the clusters were defined from the same data. "
          "Use them to rank genes, not as evidence for a population-level effect.")


def _store(path, X, labels, counts=None):
    """Cluster-style store: X (cells x genes, log1p values), obs leiden (categorical), var gene_ids."""
    a = ad.AnnData(sp.csr_matrix(np.asarray(X, dtype=np.float32)))
    a.obs_names = [f"c{i}" for i in range(X.shape[0])]
    a.var_names = [f"g{j}" for j in range(X.shape[1])]
    a.var["gene_ids"] = [f"ENSM{j}" for j in range(X.shape[1])]
    a.obs["leiden"] = pd.Categorical([str(x) for x in labels])
    if counts is not None:
        a.layers["counts"] = sp.csr_matrix(np.asarray(counts, dtype=np.float32))
    a.write_zarr(path)
    return path


def _dense(seed=0, sizes=(120, 100, 80), g=30, pdet=0.9, shift=0.8, counts=False):
    rng = np.random.default_rng(seed)
    labels = np.concatenate([np.full(s, k) for k, s in enumerate(sizes)])
    n = labels.size
    mu = rng.normal(0, 0.3, (len(sizes), g))
    mu[:, :4] += shift * np.arange(len(sizes))[:, None]  # genes 0..3 rise with the group index
    mu += 0.0
    if counts:
        lam = np.exp(mu[labels] + 0.3)
        X = np.log1p(rng.poisson(lam).astype(float))
    else:
        val = np.exp(mu[labels] + rng.normal(0, 0.4, (n, g)))
        X = np.where(rng.random((n, g)) < pdet, val, 0.0)
    return X, labels


def _run(store, out, *args, tool="cellMarkers-rs"):
    return subprocess.run([find_binary(tool), "-i", str(store), "-o", str(out), *map(str, args)],
                          check=False, capture_output=True, text=True)


def _ok(store, out, *args):
    r = _run(store, out, *args)
    assert r.returncode == 0, r.stderr
    return r


def _rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _f(x):
    return None if x == "" else float(x)


def _side(out):
    return json.loads(Path(f"{out.with_suffix('')}.cellMarkers.decisions.json").read_text())


def _contrast(rows, name):
    return {r["gene"]: r for r in rows if r["contrast"] == name}


@pytest.fixture(scope="module")
def dense_store(tmp_path_factory):
    d = tmp_path_factory.mktemp("cm_dense")
    X, lab = _dense()
    return _store(d / "dense.zarr", X, lab), X, lab


@pytest.fixture(scope="module")
def tied_store(tmp_path_factory):
    d = tmp_path_factory.mktemp("cm_tied")
    X, lab = _dense(seed=1, counts=True, g=40)
    return _store(d / "tied.zarr", X, lab), X, lab


ALL = ["--min-pct", "0", "--min-logfc", "0", "--only-pos", "false"]


def test_help_states_flags_usage_and_backslash_rule():
    r = subprocess.run([find_binary("cellMarkers-rs"), "--help"], capture_output=True, text=True, check=True)
    for flag in ["--input", "--output", "--groupby", "--metadata", "--contrast", "--test", "--tie-correct", "--logfc-method",
                 "--min-logfc", "--min-pct", "--only-pos", "--max-cells-per-group", "--p-adjust", "--write-all",
                 "--seed", "--threads"]:
        assert flag in r.stdout, flag
    assert r"'a\,b:rest'" in r.stdout
    assert "Usage: --contrast 0,1:2 --contrast 3:rest" in r.stdout


@pytest.mark.parametrize("data", ["dense", "tied"])
@pytest.mark.parametrize("tie", ["true"])
def test_statistic_matches_scipy_with_continuity(data, tie, dense_store, tied_store, tmp_path):
    store, X, lab = dense_store if data == "dense" else tied_store
    out = tmp_path / "m.tsv"
    _ok(store, out, "--contrast", "0:1", "--tie-correct", tie, *ALL)
    rows = _contrast(_rows(out), "0 vs 1")
    assert len(rows) == X.shape[1]
    for j in range(X.shape[1]):
        a, b = X[lab == 0, j], X[lab == 1, j]
        ref = stats.mannwhitneyu(a, b, use_continuity=True, method="asymptotic", alternative="two-sided")
        r = rows[f"g{j}"]
        assert r["tested"] == "true"
        assert _f(r["p"]) == pytest.approx(ref.pvalue, rel=1e-7, abs=1e-300), (data, j)
        mu = len(a) * len(b) / 2
        assert np.sign(_f(r["z"])) == np.sign(ref.statistic - mu) or ref.pvalue == 1.0


def test_tie_correct_false_matches_scanpy_default(dense_store, tmp_path):
    sc = pytest.importorskip("scanpy")
    store, _X, _lab = dense_store
    out = tmp_path / "s.tsv"
    _ok(store, out, "--contrast", "0:rest", "--tie-correct", "false", *ALL)
    rows = _contrast(_rows(out), "0 vs rest")
    adata = ad.read_zarr(store)
    sc.tl.rank_genes_groups(adata, "leiden", groups=["0"], reference="rest", method="wilcoxon", tie_correct=False)
    ref = sc.get.rank_genes_groups_df(adata, group="0").set_index("names")
    checked = 0
    for name, r in rows.items():
        s = ref.loc[name, "scores"]
        if np.isfinite(s) and _f(r["z"]) is not None:
            assert _f(r["z"]) == pytest.approx(s, rel=1e-9, abs=1e-12), name
            checked += 1
    assert checked > 20


def test_tie_correct_true_matches_scanpy_tie_variance(tied_store, tmp_path):
    """scanpy tie_correct=True has no continuity term: its z equals scipy's z without continuity."""
    sc = pytest.importorskip("scanpy")
    store, X, lab = tied_store
    out = tmp_path / "t.tsv"
    _ok(store, out, "--contrast", "0:rest", "--tie-correct", "true", *ALL)
    rows = _contrast(_rows(out), "0 vs rest")
    adata = ad.read_zarr(store)
    sc.tl.rank_genes_groups(adata, "leiden", groups=["0"], reference="rest", method="wilcoxon", tie_correct=True)
    ref = sc.get.rank_genes_groups_df(adata, group="0").set_index("names")
    checked = 0
    for j in range(X.shape[1]):
        a, b = X[lab == 0, j], X[lab != 0, j]
        nocc = stats.mannwhitneyu(a, b, use_continuity=False, method="asymptotic")
        s = ref.loc[f"g{j}", "scores"]
        if np.isfinite(s) and np.isfinite(nocc.pvalue):
            zc = _f(rows[f"g{j}"]["z"])
            assert zc is not None and abs(zc) <= abs(s) + 1e-9
            assert abs(abs(s) - abs(stats.norm.isf(nocc.pvalue / 2))) < 1e-6 * max(1.0, abs(s))
            checked += 1
    assert checked > 20


def test_min_pct_and_min_logfc_filters(dense_store, tmp_path):
    store, _X, _lab = dense_store
    out = tmp_path / "f.tsv"
    _ok(store, out, "--contrast", "0:1", "--min-pct", "0.95", "--min-logfc", "0", "--only-pos", "false", "--write-all")
    rows = _contrast(_rows(out), "0 vs 1")
    for r in rows.values():
        keep = max(_f(r["pct_a"]), _f(r["pct_b"])) >= 0.95
        assert (r["tested"] == "true") == keep
    out2 = tmp_path / "f2.tsv"
    _ok(store, out2, "--contrast", "0:1", "--min-pct", "0", "--min-logfc", "1.5", "--only-pos", "false", "--write-all")
    for r in _contrast(_rows(out2), "0 vs 1").values():
        assert (r["tested"] == "true") == (abs(_f(r["log2fc"])) >= 1.5)


def test_only_pos_true_drops_genes_down_in_a(dense_store, tmp_path):
    store, _X, _lab = dense_store
    # genes 0..3 rise with the group index: in "2 vs 0" they are up in A, in "0 vs 2" down in A
    base = ["--contrast", "0:2", "--min-pct", "0", "--min-logfc", "0.5"]
    out_pos = tmp_path / "p.tsv"
    _ok(store, out_pos, *base, "--only-pos", "true", "--write-all")
    out_abs = tmp_path / "a.tsv"
    _ok(store, out_abs, *base, "--only-pos", "false", "--write-all")
    pos = _contrast(_rows(out_pos), "0 vs 2")
    abs_ = _contrast(_rows(out_abs), "0 vs 2")
    down = [g for g, r in abs_.items() if r["tested"] == "true" and _f(r["log2fc"]) <= -0.5]
    assert down, "fixture must have genes down in A"
    for g in down:
        assert pos[g]["tested"] == "false" and pos[g]["z"] == ""
        assert abs_[g]["tested"] == "true"


def test_sets_and_rest_include_groups_named_in_no_contrast(dense_store, tmp_path):
    store, _X, _lab = dense_store
    out = tmp_path / "s.tsv"
    _ok(store, out, "--contrast", "0,1:2", "--contrast", "0:rest", *ALL)
    rows = _rows(out)
    r = next(r for r in rows if r["contrast"] == "0+1 vs 2")
    assert (r["group_a"], r["group_b"], r["n_a"], r["n_b"]) == ("0+1", "2", "220", "80")
    r = next(r for r in rows if r["contrast"] == "0 vs rest")
    assert (r["group_a"], r["group_b"], r["n_a"], r["n_b"]) == ("0", "rest", "120", "180")
    out2 = tmp_path / "s2.tsv"
    _ok(store, out2, "--contrast", "0:1", *ALL)
    r = _rows(out2)[0]
    assert (r["n_a"], r["n_b"]) == ("120", "100")


def test_default_is_every_group_against_rest(dense_store, tmp_path):
    store, _X, _lab = dense_store
    out = tmp_path / "d.tsv"
    _ok(store, out, *ALL)
    names = [r["contrast"] for r in _rows(out)]
    assert {"0 vs rest", "1 vs rest", "2 vs rest"} == set(names)
    assert names.index("0 vs rest") < names.index("1 vs rest") < names.index("2 vs rest")


@pytest.mark.parametrize("spec,msg", [
    ("2:0,2", 'contrast "2:0,2": group "2" is on both sides'),
    ("9:0", 'contrast "9:0": group "9" not found'),
    ("0:", 'contrast "0:": side B has an empty group label'),
])
def test_bad_contrast_exits_2(dense_store, tmp_path, spec, msg):
    store, _, _ = dense_store
    r = _run(store, tmp_path / "e.tsv", "--contrast", spec)
    assert r.returncode == 2 and msg in r.stderr, r.stderr


def test_output_must_be_tsv(dense_store, tmp_path):
    r = _run(dense_store[0], tmp_path / "x.csv")
    assert r.returncode == 2 and ".tsv" in r.stderr


def test_max_cells_per_group_is_seeded(dense_store, tmp_path):
    store, _X, _lab = dense_store
    a, b, c = tmp_path / "a.tsv", tmp_path / "b.tsv", tmp_path / "c.tsv"
    common = ["--contrast", "0:1", "--max-cells-per-group", "50", *ALL]
    _ok(store, a, *common, "--seed", "7")
    _ok(store, b, *common, "--seed", "7")
    _ok(store, c, *common, "--seed", "8")
    assert a.read_bytes() == b.read_bytes()
    assert a.read_bytes() != c.read_bytes()
    r = _rows(a)[0]
    assert (r["n_a"], r["n_b"]) == ("50", "50")
    assert _side(a)["diagnostics"]["downsampled"] == {"0 vs 1": {"a": [120, 50], "b": [100, 50]}}


def test_write_all_has_tested_column_and_order(dense_store, tmp_path):
    store, _X, _lab = dense_store
    out = tmp_path / "w.tsv"
    _ok(store, out, "--contrast", "0:1", "--write-all")
    rows = _rows(out)
    tested = [r for r in rows if r["tested"] == "true"]
    untested = [r for r in rows if r["tested"] == "false"]
    assert tested and untested
    assert rows[: len(tested)] == tested
    for r in untested:
        assert r["z"] == "" and r["p"] == "" and r["p_adj"] == ""
    assert [int(r["gene"][1:]) for r in untested] == sorted(int(r["gene"][1:]) for r in untested)
    scored = [r for r in tested if r["score"] != ""]
    assert rows[: len(scored)] == scored
    zs = [_f(r["z"]) for r in tested[len(scored):]]
    assert zs == sorted(zs, reverse=True)
    plain = tmp_path / "p.tsv"
    _ok(store, plain, "--contrast", "0:1")
    assert all(r["tested"] == "true" for r in _rows(plain))


def _bh_ref(p, m):
    return stats.false_discovery_control(np.concatenate([p, np.ones(m - len(p))]), method="bh")[: len(p)]


def _holm_ref(p, z, idx, m):
    order = np.lexsort((idx, -np.abs(z), p))
    ps = p[order]
    adj = np.minimum(np.maximum.accumulate((m - np.arange(len(ps))) * ps), 1.0)
    out = np.empty_like(adj)
    out[order] = adj
    return out


@pytest.mark.parametrize("method", ["bh", "holm"])
def test_p_adjust_matches_scipy_and_holm_reference(dense_store, method, tmp_path):
    store, X, _lab = dense_store
    out = tmp_path / "adj.tsv"
    _ok(store, out, "--contrast", "0:1", "--p-adjust", method, *ALL)
    rows = _rows(out)
    m = X.shape[1]
    p = np.array([_f(r["p"]) for r in rows])
    z = np.array([_f(r["z"]) for r in rows])
    idx = np.array([int(r["gene"][1:]) for r in rows])
    padj = np.array([_f(r["p_adj"]) for r in rows])
    ref = _bh_ref(p, m) if method == "bh" else _holm_ref(p, z, idx, m)
    np.testing.assert_allclose(padj, ref, rtol=1e-9, atol=1e-300)
    assert {r["p_adj_method"] for r in rows} == {method}


def test_p_zero_underflow_ranks_by_abs_z_and_adjusts_to_zero(tmp_path):
    # two perfectly separated groups of 1000 cells: the gene separation gives z ~ 38, p underflows to 0
    rng = np.random.default_rng(3)
    n = 1000
    X = np.zeros((2 * n, 6))
    X[:n, 0] = 2.0
    X[n:, 0] = 1.0
    X[:n, 1] = np.where(rng.random(n) < 0.97, 2.0, 0.0)
    X[n:, 1] = 1.0
    X[:, 2:] = np.log1p(rng.poisson(1.0, (2 * n, 4)))
    lab = np.repeat([0, 1], n)
    store = _store(tmp_path / "u.zarr", X, lab)
    out = tmp_path / "u.tsv"
    _ok(store, out, "--contrast", "0:1", *ALL)
    rows = _rows(out)
    zeros = [r for r in rows if r["p"] == "0"]
    assert zeros, "fixture must underflow"
    assert all(r["p_adj"] == "0" for r in zeros)
    absz = [abs(_f(r["z"])) for r in zeros]
    assert absz == sorted(absz, reverse=True)
    assert _side(out)["diagnostics"]["p_underflow"] == len(zeros)


def test_score_formula_and_orders_rows(dense_store, tmp_path):
    store, _X, _lab = dense_store
    out = tmp_path / "s.tsv"
    _ok(store, out, "--contrast", "0:1", "--write-all")
    rows = _rows(out)
    sig = [r for r in rows if r["tested"] == "true" and _f(r["p_adj"]) < 0.05]
    assert sig, "fixture must have significant genes"

    def mm(v):
        lo, hi = min(v), max(v)
        return [(x - lo) / (hi - lo) if hi > lo else 0.0 for x in v]

    sp = mm([-np.log10(max(_f(r["p_adj"]), 1e-300)) for r in sig])
    sl = mm([abs(_f(r["log2fc"])) for r in sig])
    raw = mm([(a * 3 + b * 7) * _f(r["pct_a"]) * (1 - _f(r["pct_b"])) for a, b, r in zip(sp, sl, sig)])
    for r, want in zip(sig, raw):
        assert _f(r["score"]) == pytest.approx(want, abs=1e-6)
    assert max(_f(r["score"]) for r in sig) == pytest.approx(1.0) and min(_f(r["score"]) for r in sig) == pytest.approx(0.0)
    assert all(r["score"] == "" for r in rows if r not in sig)
    scores = [_f(r["score"]) for r in rows if r["score"] != ""]
    assert scores == sorted(scores, reverse=True)
    assert [r["score"] != "" for r in rows[: len(sig)]] == [True] * len(sig), "scored rows come first"
    assert "score_rule" in _side(out)["diagnostics"]


def test_tsv_and_csv_hold_the_same_rows(dense_store, tmp_path):
    store, _, _ = dense_store
    out = tmp_path / "tc.tsv"
    _ok(store, out, "--contrast", "0:rest", "--contrast", "1:2", "--write-all")
    with open(out, newline="") as f:
        tsv = [line.rstrip("\n").split("\t") for line in f]
    with open(out.with_suffix(".csv"), newline="") as f:
        csv_rows = list(csv.reader(f))
    assert tsv == csv_rows
    assert tsv[0] == ["contrast", "group_a", "group_b", "gene", "gene_id", "n_a", "n_b", "pct_a", "pct_b", "mean_a",
                      "mean_b", "log2fc", "z", "p", "p_adj", "score", "tested", "p_adj_method", "within"]


def test_decisions_json_keys_counts_and_caveat(dense_store, tmp_path):
    store, X, _lab = dense_store
    out = tmp_path / "dj.tsv"
    _ok(store, out, "--contrast", "0:rest", "--contrast", "1:2", *ALL)
    d = _side(out)
    assert set(d) == {"schema", "tool", "version", "phase", "resolved", "rules", "counts", "warnings", "diagnostics"}
    assert (d["schema"], d["tool"], d["phase"]) == (1, "cellMarkers", "markers")
    assert d["resolved"] == {} and d["rules"] == {}
    assert d["counts"]["cells"] == X.shape[0] and d["counts"]["groups"] == 3 and d["counts"]["contrasts"] == 2
    assert d["counts"]["cells_per_group"] == {"0": 120, "1": 100, "2": 80}
    assert d["counts"]["contrast_cells"] == {"0 vs rest": {"a": 120, "b": 180}, "1 vs 2": {"a": 100, "b": 80}}
    assert set(d["counts"]["genes_tested"]) == {"0 vs rest", "1 vs 2"}
    g = d["diagnostics"]
    assert g["p_caveat"] == CAVEAT
    assert g["p_adjust"] == "bh" and "Benjamini-Hochberg over all 30 genes" in g["p_adjust_rule"]
    assert g["tie_correct"] is True and g["only_pos"] is False and g["write_all"] is False
    assert g["table_tsv"] == str(out.resolve()) and g["table_csv"] == str(out.with_suffix(".csv").resolve())


def test_small_side_warning(tmp_path):
    X, lab = _dense(sizes=(15, 100, 80), seed=5)
    store = _store(tmp_path / "small.zarr", X, lab)
    out = tmp_path / "small.tsv"
    _ok(store, out, "--contrast", "0:1", *ALL)
    assert any("side a has 15 cells" in w for w in _side(out)["warnings"])


def test_store_is_not_written(dense_store, tmp_path):
    store, _, _ = dense_store

    def snap():
        return {p.relative_to(store): p.read_bytes() for p in store.rglob("*") if p.is_file()}
    before = snap()
    _ok(store, tmp_path / "ro.tsv", "--contrast", "0:rest")
    assert snap() == before
    assert not any(p.name.endswith(".tsv") for p in store.rglob("*"))


def test_martzloff_chain_then_cellmarkers(tmp_path):
    if not MARTZLOFF.exists():
        pytest.skip("martzloff data not available (symlink data/ from the master checkout)")
    bins = {n: find_binary(n) for n in ("cellQC-rna-rs", "cellRNA-rs", "cellNeighbors-rs", "cellCluster-rs")}
    d = tmp_path
    steps = [
        [bins["cellQC-rna-rs"], "-i", str(MARTZLOFF), "-o", str(d / "01_qc.zarr"), "--mt-prefix", "mt-"],
        [bins["cellRNA-rs"], "-i", str(d / "01_qc.zarr"), "-o", str(d / "02_rna.zarr"), "-p", "4"],
    ]
    for cmd in steps:
        r = subprocess.run(cmd, check=False, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
    graph = d / "03_graph.zarr"
    shutil.copytree(d / "02_rna.zarr", graph)
    for cmd in ([bins["cellNeighbors-rs"], "-i", str(graph), "-k", "14", "-p", "4"],
                [bins["cellCluster-rs"], "-i", str(graph), "--resolution", "0.4", "-p", "4"]):
        r = subprocess.run(cmd, check=False, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
    out = d / "06_markers.tsv"
    _ok(graph, out)
    rows = _rows(out)
    dec = _side(out)
    contrasts = {r["contrast"] for r in rows}
    assert len(contrasts) == dec["counts"]["groups"] >= 2 and all(c.endswith(" vs rest") for c in contrasts)
    assert dec["counts"]["cells"] > 6000



def _meta_rows(n=300, condition=None, sample=None):
    """Metadata rows for the dense_store cells c0..c{n-1}: sample S{i%3}, condition trt (even) or ctrl (odd)."""
    cond = condition or (lambda i: "trt" if i % 2 == 0 else "ctrl")
    samp = sample or (lambda i: f"S{i % 3}")
    return [[f"c{i}", samp(i), cond(i)] for i in range(n)]


def _write_meta(path, rows, header=("barcode", "sample", "condition")):
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    return path


def test_metadata_na_left_out_and_warned(dense_store, tmp_path):
    store, _X, _lab = dense_store
    meta = _write_meta(tmp_path / "m.tsv", _meta_rows(condition=lambda i: "" if i < 10 else ("trt" if i % 2 == 0 else "ctrl")))
    out = tmp_path / "s.tsv"
    _ok(store, out, "--groupby", "condition", "--metadata", meta, "--contrast", "trt:ctrl", *ALL)
    r0 = next(iter(_contrast(_rows(out), "trt vs ctrl").values()))
    assert (r0["n_a"], r0["n_b"]) == ("145", "145")
    dec = _side(out)
    assert dec["diagnostics"]["metadata"]["na"] == {"sample": 0, "condition": 10}
    assert any('metadata column "condition": 10 cells' in w for w in dec["warnings"])
    assert not any('"sample"' in w for w in dec["warnings"])


def test_metadata_extra_rows_ignored_with_one_warning(dense_store, tmp_path):
    store, _X, _lab = dense_store
    meta = _write_meta(tmp_path / "m.tsv", _meta_rows() + [["x999", "S0", "trt"], ["x998", "S1", "ctrl"]])
    out = tmp_path / "s.tsv"
    _ok(store, out, "--groupby", "condition", "--metadata", meta, "--contrast", "trt:ctrl", *ALL)
    dec = _side(out)
    assert dec["diagnostics"]["metadata"]["rows"] == 302
    assert [w for w in dec["warnings"] if "not cells of the store" in w] and any("2 rows are not cells" in w for w in dec["warnings"])


def test_metadata_missing_store_cells_named_first_five(dense_store, tmp_path):
    store, _X, _lab = dense_store
    meta = _write_meta(tmp_path / "m.tsv", _meta_rows()[7:])
    r = _run(store, tmp_path / "s.tsv", "--groupby", "condition", "--metadata", meta, "--contrast", "trt:ctrl", *ALL)
    assert r.returncode == 2
    assert "7 store cells are missing from the file, e.g. c0, c1, c2, c3, c4" in r.stderr


def test_metadata_duplicate_header_exits_2(dense_store, tmp_path):
    store, _X, _lab = dense_store
    meta = _write_meta(tmp_path / "m.tsv", _meta_rows(), header=("barcode", "sample", "sample"))
    r = _run(store, tmp_path / "s.tsv", "--groupby", "sample", "--metadata", meta, "--contrast", "S0:S1", *ALL)
    assert r.returncode == 2
    assert 'duplicate column "sample"' in r.stderr


def test_metadata_header_equal_to_obs_column_exits_2(dense_store, tmp_path):
    store, _X, _lab = dense_store
    meta = _write_meta(tmp_path / "m.tsv", _meta_rows(), header=("barcode", "leiden", "condition"))
    r = _run(store, tmp_path / "s.tsv", "--groupby", "condition", "--metadata", meta, "--contrast", "trt:ctrl", *ALL)
    assert r.returncode == 2
    assert 'column "leiden" has the name of an obs column' in r.stderr


def test_metadata_groupby_over_100_distinct_values_exits_2(dense_store, tmp_path):
    store, _X, _lab = dense_store
    meta = _write_meta(tmp_path / "m.tsv", _meta_rows(condition=lambda i: f"v{i}"))
    r = _run(store, tmp_path / "s.tsv", "--groupby", "condition", "--metadata", meta, "--contrast", "v0:v1", *ALL)
    assert r.returncode == 2
    assert '"condition" has 300 distinct values' in r.stderr


def test_within_contrast_label_column_and_counts(dense_store, tmp_path):
    store, _X, _lab = dense_store
    meta = _write_meta(tmp_path / "m.tsv", _meta_rows())
    out = tmp_path / "w.tsv"
    _ok(store, out, "--contrast", "0:rest@sample=S0", "--metadata", meta, *ALL)
    rows = _rows(out)
    assert {r["contrast"] for r in rows} == {"0 vs rest in sample=S0"}
    assert {r["within"] for r in rows} == {"sample=S0"}
    r0 = rows[0]
    # group 0 cells with S0 = 40; rest (groups 1 and 2) inside the S0 subset = 60
    assert (r0["n_a"], r0["n_b"]) == ("40", "60")
    plain = tmp_path / "p.tsv"
    _ok(store, plain, "--contrast", "0:rest", *ALL)
    assert {r["within"] for r in _rows(plain)} == {""}


def test_within_contrast_matches_scanpy_on_subset(dense_store, tmp_path):
    sc = pytest.importorskip("scanpy")
    store, _X, _lab = dense_store
    meta = _write_meta(tmp_path / "m.tsv", _meta_rows())
    out = tmp_path / "w.tsv"
    _ok(store, out, "--contrast", "0:rest@sample=S0,S1", "--metadata", meta, "--tie-correct", "false",
        "--logfc-method", "scanpy", *ALL)
    rows = _contrast(_rows(out), "0 vs rest in sample=S0+S1")
    adata = ad.read_zarr(store)
    adata = adata[[i % 3 != 2 for i in range(adata.n_obs)]].copy()
    adata.obs["leiden"] = adata.obs["leiden"].cat.remove_unused_categories()
    sc.tl.rank_genes_groups(adata, "leiden", groups=["0"], reference="rest", method="wilcoxon", tie_correct=False)
    ref = sc.get.rank_genes_groups_df(adata, group="0").set_index("names")
    checked = 0
    for name, r in rows.items():
        s, lfc = ref.loc[name, "scores"], ref.loc[name, "logfoldchanges"]
        if np.isfinite(s) and np.isfinite(lfc) and _f(r["z"]) is not None:
            assert _f(r["z"]) == pytest.approx(s, rel=1e-9, abs=1e-12), name
            assert _f(r["log2fc"]) == pytest.approx(lfc, rel=1e-6, abs=1e-9), name
            checked += 1
    assert checked > 20


def test_escaped_at_and_equals_round_trip(dense_store, tmp_path):
    store, _X, _lab = dense_store
    rows = [[f"c{i}", "t", "a@b" if i < 120 else ("c=d" if i < 220 else "e")] for i in range(300)]
    meta = _write_meta(tmp_path / "m.tsv", rows, header=("barcode", "tag@2", "grp=1"))
    out = tmp_path / "e.tsv"
    _ok(store, out, "--groupby", "grp=1", "--metadata", meta, "--contrast", r"a\@b:c\=d@tag\@2=t", *ALL)
    r0 = next(iter(_contrast(_rows(out), "a@b vs c=d in tag@2=t").values()))
    assert (r0["n_a"], r0["n_b"], r0["within"]) == ("120", "100", "tag@2=t")


def test_help_shows_within_example():
    r = subprocess.run([find_binary("cellMarkers-rs"), "--help"], capture_output=True, text=True, check=True)
    assert "--contrast Ret1:Ret2@leiden=3,4" in r.stdout


RSCRIPT = os.environ.get("CELLMARKERS_RSCRIPT") or shutil.which("Rscript")


def _r_has(*pkgs):
    if not RSCRIPT:
        return False
    names = ", ".join(f'"{p}"' for p in pkgs)
    code = f"for (p in c({names})) if (!requireNamespace(p, quietly = TRUE)) quit(status = 3)"
    return subprocess.run([RSCRIPT, "--vanilla", "-e", code], check=False, capture_output=True).returncode == 0


needs_mast = pytest.mark.skipif(not _r_has("MAST", "SingleCellExperiment", "Matrix"), reason="R with MAST not available")
needs_edger = pytest.mark.skipif(not _r_has("edgeR", "Matrix"), reason="R with edgeR not available")

# Hand-written reference code, run outside the tool on the same inputs (CSV in, CSV out).
HAND_MAST = """
suppressPackageStartupMessages({library(MAST); library(Matrix)})
args <- commandArgs(TRUE)
d <- read.csv(args[1], check.names = FALSE)
genes <- grep("^g[0-9]+$", names(d), value = TRUE)
expr <- t(as.matrix(d[, genes]))
colnames(expr) <- d$cell
rownames(expr) <- genes
cData <- data.frame(wellKey = d$cell, group = factor(d$group, levels = c("A", "B")),
                    cdr = as.numeric(scale(d$cdr)), row.names = d$cell)
sca <- FromMatrix(expr, cData, data.frame(primerid = genes, row.names = genes))
dt <- summary(zlm(~ group + cdr, sca), doLRT = "groupB")$datatable
h <- dt[dt$component == "H" & dt$contrast == "groupB", ]
write.csv(data.frame(gene = h$primerid, p = h[["Pr(>Chisq)"]]), args[2], row.names = FALSE)
"""

HAND_EDGER = """
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(TRUE)
d <- read.csv(args[1], check.names = FALSE)
genes <- grep("^g[0-9]+$", names(d), value = TRUE)
counts <- t(as.matrix(d[, genes]))
colnames(counts) <- d$profile
rownames(counts) <- genes
y <- calcNormFactors(DGEList(counts = counts))
design <- model.matrix(~ factor(d$sample) + factor(d$side, levels = c("A", "B")))
y <- estimateDisp(y, design)
p <- glmQLFTest(glmQLFit(y, design), coef = ncol(design))$table$PValue
write.csv(data.frame(gene = genes, p = p), args[2], row.names = FALSE)
"""


def _hand_r(tmp_path, script, table):
    """Runs a hand-written R script on `table`; returns its p-values indexed by gene."""
    src, inp, out = tmp_path / "hand.R", tmp_path / "in.csv", tmp_path / "hand.csv"
    src.write_text(script)
    table.to_csv(inp, index=False)
    r = subprocess.run([RSCRIPT, "--vanilla", str(src), str(inp), str(out)], check=False, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return pd.read_csv(out).set_index("gene")["p"]


def _write_meta_tsv(path, samples, conds=None):
    conds = conds or ["x"] * len(samples)
    lines = ["barcode\tsample\tcondition"] + [f"c{i}\t{s}\t{c}" for i, (s, c) in enumerate(zip(samples, conds))]
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture(scope="module")
def counts_store(tmp_path_factory):
    """Cluster store with a raw counts layer (expm1 of the log1p values, exact integers)."""
    d = tmp_path_factory.mktemp("cm_counts")
    X, lab = _dense(counts=True)
    return _store(d / "counts.zarr", X, lab, counts=np.rint(np.expm1(X))), X, lab


def test_help_documents_mast_pseudobulk_and_r(tmp_path):
    r = subprocess.run([find_binary("cellMarkers-rs"), "--help"], capture_output=True, text=True, check=False)
    assert r.returncode == 0
    for needle in ("mast", "pseudobulk", "--rscript", "--sample", "--min-cells", "--design", "CELLMARKERS_RSCRIPT", "needs R with"):
        assert needle in r.stdout, needle


@pytest.mark.parametrize("test,pkg", [("mast", "MAST"), ("pseudobulk", "edgeR")])
def test_missing_r_is_usage_error(counts_store, tmp_path, test, pkg):
    store, _, _ = counts_store
    r = _run(store, tmp_path / "o.tsv", "--contrast", "0:1", "--test", test, "--sample", "sample",
             "--rscript", "/nonexistent/Rscript", *ALL)
    assert r.returncode == 2
    assert f"{test} needs R with {pkg}; not available in this image" in r.stderr


def test_pseudobulk_usage_errors(counts_store, tmp_path):
    store, _, _ = counts_store
    r = _run(store, tmp_path / "o.tsv", "--contrast", "0:1", "--test", "pseudobulk",
             "--rscript", "/nonexistent/Rscript", *ALL)
    assert r.returncode == 2
    assert "pseudobulk needs --sample COL" in r.stderr
    r = _run(store, tmp_path / "o.tsv", "--contrast", "0:1", "--min-cells", "0", *ALL)
    assert r.returncode == 2


@needs_edger
def test_pseudobulk_refuses_two_samples_on_one_side(counts_store, tmp_path):
    store, _, lab = counts_store
    samples = [f"S{i % 2}" if lab[i] == 0 else f"S{2 + i % 3}" for i in range(len(lab))]
    meta = _write_meta_tsv(tmp_path / "m.tsv", samples)
    r = _run(store, tmp_path / "o.tsv", "--contrast", "0:1", "--test", "pseudobulk", "--sample", "sample",
             "--metadata", str(meta), "--rscript", RSCRIPT, *ALL)
    assert r.returncode == 2
    assert "pseudobulk needs at least 3 samples per side (a: 2, b: 3)" in r.stderr


@needs_mast
def test_mast_matches_hand_run_r(counts_store, tmp_path):
    store, X, lab = counts_store
    out = tmp_path / "mast.tsv"
    _ok(store, out, "--contrast", "0:1", "--test", "mast", "--rscript", RSCRIPT, *ALL)
    cells = np.where(np.isin(lab, [0, 1]))[0]
    table = pd.DataFrame(X[cells], columns=[f"g{j}" for j in range(X.shape[1])])
    table.insert(0, "cell", [f"c{i}" for i in cells])
    table.insert(1, "group", np.where(lab[cells] == 0, "A", "B"))
    table["cdr"] = (X > 0).sum(axis=1)[cells]
    hand = _hand_r(tmp_path, HAND_MAST, table)
    tool = pd.read_csv(out, sep="\t").set_index("gene")["p"].loc[hand.index]
    assert np.isfinite(hand.to_numpy()).all()
    np.testing.assert_allclose(tool.to_numpy(), hand.to_numpy(), rtol=1e-6)
    dec = _side(out)
    assert dec["diagnostics"]["test"]["package"] == "MAST"


@needs_edger
def test_pseudobulk_matches_hand_edger(counts_store, tmp_path):
    store, X, lab = counts_store
    counts = np.rint(np.expm1(X))
    samples = np.array([f"S{i % 3}" for i in range(len(lab))])
    meta = _write_meta_tsv(tmp_path / "m.tsv", list(samples))
    out = tmp_path / "pb.tsv"
    _ok(store, out, "--contrast", "0:1", "--test", "pseudobulk", "--sample", "sample",
        "--metadata", str(meta), "--rscript", RSCRIPT, *ALL)
    rows = []
    for s in ("S0", "S1", "S2"):
        for side, g in (("A", 0), ("B", 1)):
            idx = np.where((lab == g) & (samples == s))[0]
            sums = dict(zip([f"g{j}" for j in range(X.shape[1])], counts[idx].sum(axis=0)))
            rows.append({"profile": f"p{len(rows)}", "sample": s, "side": side, **sums})
    hand = _hand_r(tmp_path, HAND_EDGER, pd.DataFrame(rows))
    tool = pd.read_csv(out, sep="\t").set_index("gene")["p"].loc[hand.index]
    assert np.isfinite(hand.to_numpy()).all()
    np.testing.assert_allclose(tool.to_numpy(), hand.to_numpy(), rtol=1e-6)
    dec = _side(out)
    assert dec["diagnostics"]["pseudobulk"]["0 vs 1"]["design"] == "~sample+group"
    assert dec["diagnostics"]["test"]["package"] == "edgeR"


@needs_edger
def test_pseudobulk_within_metadata_run(counts_store, tmp_path):
    store, _, lab = counts_store
    samples = [f"S{i % 3}" for i in range(len(lab))]
    conds = ["trt" if i % 2 == 0 else "ctrl" for i in range(len(lab))]
    meta = _write_meta_tsv(tmp_path / "m.tsv", samples, conds)
    out = tmp_path / "within.tsv"
    _ok(store, out, "--contrast", "0:rest@condition=trt", "--test", "pseudobulk", "--sample", "sample",
        "--metadata", str(meta), "--rscript", RSCRIPT, *ALL)
    rows = pd.read_csv(out, sep="\t")
    assert set(rows["within"]) == {"condition=trt"}
    assert rows["p"].between(0, 1).all()
    dec = _side(out)
    assert dec["diagnostics"]["pseudobulk"]["0 vs rest in condition=trt"]["samples_a"] == 3

