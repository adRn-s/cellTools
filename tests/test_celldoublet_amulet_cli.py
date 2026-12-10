"""cellDoublet-amulet CLI on synthetic fragments: diploid-like singlets plus planted doublets.

A singlet puts one or two fragments at each of its accessible sites (never more than two overlapping,
apart from a few artefacts); a doublet is the union of two singlets, so shared sites reach three or four.
"""
import gzip
import subprocess

import numpy as np
import pytest
import scipy.sparse as sp

from cellTools.celldoublet_amulet import _find

anndata = pytest.importorskip("anndata")

N_SINGLET = 300
N_DOUBLET = 40
N_SITES = 30_000


def _make(tmp_path):
    rng = np.random.default_rng(4)
    sites_chr = rng.integers(1, 3, size=N_SITES)  # chr1 / chr2
    sites_pos = rng.integers(1_000, 90_000_000, size=N_SITES)

    def singlet():
        depth = int(rng.integers(900, 1800))
        picked = rng.choice(N_SITES, depth, replace=False)
        frags = []
        for s in picked:
            for _ in range(int(rng.integers(1, 3))):
                st = int(sites_pos[s] + rng.integers(-30, 30))
                frags.append((int(sites_chr[s]), st, st + 200))
        for _ in range(rng.poisson(1.0)):  # artefact: a triple stack
            c, p = int(rng.integers(1, 3)), int(rng.integers(1_000, 90_000_000))
            frags += [(c, p + d, p + d + 200) for d in (0, 10, 20)]
        return frags

    cells = {f"S{i:04d}-1": singlet() for i in range(N_SINGLET)}
    keys = list(cells)
    for i in range(N_DOUBLET):
        a, b = rng.choice(N_SINGLET, 2, replace=False)
        cells[f"D{i:03d}-1"] = cells[keys[a]] + cells[keys[b]]
    cells["LOW-1"] = singlet()[:20]
    cells["X-1"] = [(1, 5_000, 5_200)]
    rows = []
    for bc, frags in cells.items():
        rows += [(c, s, e, bc) for c, s, e in frags]
    rows += [(99, 1000 + 10 * k, 1200 + 10 * k, "S0000-1") for k in range(5)]  # chr99 is not an autosome we expect... it is numeric
    rows.sort(key=lambda r: (r[0], r[1]))
    path = tmp_path / "fragments.tsv.gz"
    with gzip.open(path, "wt") as f:
        f.write("# comment\n")
        for c, s, e, bc in rows:
            f.write(f"chr{c}\t{s}\t{e}\t{bc}\t1\n")
        f.write("chrX\t100\t300\tS0000-1\t1\n")
    names = list(cells)
    ad = anndata.AnnData(X=sp.csr_matrix(np.ones((len(names), 3), dtype=np.float32)))
    ad.obs_names = names
    ad.var_names = ["a", "b", "c"]
    ad.write_zarr(tmp_path / "atac.zarr")
    return names


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("amulet")
    return d, _make(d)


def _run(d, out, *extra):
    return subprocess.run(
        [_find(), "-i", str(d / "atac.zarr"), "-f", str(d / "fragments.tsv.gz"), "-o", str(out), *extra],
        check=False, capture_output=True, text=True,
    )


def _scores(path):
    rows = [ln.split("\t") for ln in path.read_text().splitlines()[1:]]
    return {r[0]: (float(r[1]), r[2] == "true") for r in rows}


def test_planted_doublets_are_flagged(data, tmp_path):
    d, names = data
    out = tmp_path / "o.zarr"
    r = _run(d, out)
    assert r.returncode == 0, r.stderr
    sc = _scores(tmp_path / "o.doublet_scores.tsv")
    assert set(sc) == set(names)
    dbl = [n for n in names if n.startswith("D")]
    sing = [n for n in names if n.startswith("S")]
    assert np.mean([sc[n][1] for n in dbl]) >= 0.9, r.stderr
    assert np.mean([sc[n][1] for n in sing]) <= 0.03, r.stderr
    kept = anndata.read_zarr(out)
    removed = anndata.read_zarr(tmp_path / "o.doublets.zarr")
    assert kept.n_obs + removed.n_obs == len(names)
    assert removed.obs["predicted_doublet"].all() and not kept.obs["predicted_doublet"].any()


def test_low_depth_cells_are_kept_unscored(data, tmp_path):
    d, _ = data
    out = tmp_path / "o.zarr"
    assert _run(d, out).returncode == 0
    sc = _scores(tmp_path / "o.doublet_scores.tsv")
    for n in ("LOW-1", "X-1"):
        assert np.isnan(sc[n][0]) and not sc[n][1]
    assert {"LOW-1", "X-1"} <= set(anndata.read_zarr(out).obs_names)
    table = (tmp_path / "o.doublet_overlaps.tsv").read_text().splitlines()
    assert table[0].split("\t") == ["barcode", "n_fragments", "n_overlap_loci", "expected_loci", "p_value", "q_value"]


def test_blacklist_removes_fragments(data, tmp_path):
    d, _ = data
    bl = tmp_path / "bl.bed"
    bl.write_text("chr1\t0\t100000000\nchr2\t0\t100000000\n")
    r = _run(d, tmp_path / "o.zarr", "--blacklist", str(bl))
    assert r.returncode != 0 and ("none of" in r.stderr or "need at least 20" in r.stderr), r.stderr


def test_unsorted_fragments_are_rejected(data, tmp_path):
    d, _ = data
    bad = tmp_path / "bad.tsv"
    bad.write_text("chr1\t1\t200\tS0000-1\t1\nchr2\t1\t200\tS0000-1\t1\nchr1\t5\t300\tS0000-1\t1\n")
    r = subprocess.run([_find(), "-i", str(d / "atac.zarr"), "-f", str(bad), "-o", str(tmp_path / "o.zarr")],
                       check=False, capture_output=True, text=True)
    assert r.returncode != 0 and "not sorted" in r.stderr


@pytest.mark.parametrize("null", ["poisson", "nb2", "nb1"])
def test_every_null_distribution_flags_the_planted_doublets(data, tmp_path, null):
    d, names = data
    r = _run(d, tmp_path / "o.zarr", "--null", null)
    assert r.returncode == 0, r.stderr
    sc = _scores(tmp_path / "o.doublet_scores.tsv")
    assert np.mean([sc[n][1] for n in names if n.startswith("D")]) >= 0.9, r.stderr


def test_auto_reports_its_choice_and_fixed_dispersion_is_used(data, tmp_path):
    d, _ = data
    r = _run(d, tmp_path / "a.zarr")
    assert r.returncode == 0 and "--null auto, AIC:" in r.stderr and "chose" in r.stderr, r.stderr
    r = _run(d, tmp_path / "b.zarr", "--null", "nb2", "--dispersion", "0.25")
    assert r.returncode == 0 and "Nb2 parameter 0.250" in r.stderr, r.stderr
    assert _run(d, tmp_path / "c.zarr", "--dispersion", "-1").returncode != 0


def test_min_fragments_auto_scores_cells_by_expected_loci(data, tmp_path):
    d, names = data
    r = _run(d, tmp_path / "a.zarr", "--min-fragments", "auto")
    assert r.returncode == 0, r.stderr
    assert "--min-fragments auto:" in r.stderr and "expect >= 1 overlap loci" in r.stderr, r.stderr
    sc = _scores(tmp_path / "a.doublet_scores.tsv")
    for n in ("LOW-1", "X-1"):
        assert np.isnan(sc[n][0]) and not sc[n][1]
    assert np.mean([sc[n][1] for n in names if n.startswith("D")]) >= 0.8, r.stderr
    # every scored cell expects at least the minimum; every unscored one with fragments expects less
    rows = [ln.split("\t") for ln in (tmp_path / "a.doublet_overlaps.tsv").read_text().splitlines()[1:]]
    exp = [float(r_[3]) for r_ in rows if r_[3] != "NaN"]
    assert exp and min(exp) >= 1.0 - 1e-9
    # a higher bar (the median expectation) scores fewer cells
    bar = float(np.median(exp))
    r2 = _run(d, tmp_path / "b.zarr", "--min-fragments", "auto", "--min-expected-loci", f"{bar:.3f}")
    assert r2.returncode == 0, r2.stderr
    n1 = sum(not np.isnan(v[0]) for v in sc.values())
    n2 = sum(not np.isnan(v[0]) for v in _scores(tmp_path / "b.doublet_scores.tsv").values())
    assert 20 <= n2 < n1, (n1, n2, bar)


def test_min_fragments_integer_still_works_and_junk_is_rejected(data, tmp_path):
    d, _ = data
    r = _run(d, tmp_path / "i.zarr", "--min-fragments", "800")
    assert r.returncode == 0, r.stderr
    sc = _scores(tmp_path / "i.doublet_scores.tsv")
    assert np.isnan(sc["LOW-1"][0])
    for bad in ("few", "-5"):
        r = _run(d, tmp_path / "bad.zarr", f"--min-fragments={bad}")
        assert r.returncode != 0 and "--min-fragments" in r.stderr, (bad, r.stderr)
    assert _run(d, tmp_path / "bad.zarr", "--min-fragments", "auto", "--min-expected-loci", "0").returncode != 0
