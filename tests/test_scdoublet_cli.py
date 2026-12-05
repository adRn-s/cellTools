"""scDoublet (auto-detecting dispatcher): detection, single-input runs and a multiome pair.

The RNA toy data (two populations plus planted doublets) comes from test_scdoublet_rna_cli; the ATAC
store has the same barcodes, with doublets as the sum of one A and one B cell.
"""
import subprocess
import sys

import numpy as np
import pytest
import scipy.sparse as sp

from cellTools.scdoublet import detect, main
from cellTools.scrna import _find as find_rna
from rna_qc import run_qc
from test_scdoublet_rna_cli import N_PER_POP, N_PLANTED, _make_counts, _write_h5

anndata = pytest.importorskip("anndata")

N_TILES = 3000


def _atac_store(path, names):
    rng = np.random.default_rng(9)
    base = rng.gamma(0.4, 1.0, size=N_TILES)
    pa, pb = base.copy(), base.copy()
    pa[:300] *= 20.0
    pb[300:600] *= 20.0
    pa, pb = pa / pa.sum(), pb / pb.sum()

    def cells(p, n):
        return np.stack([rng.multinomial(d, p) for d in rng.integers(3000, 6000, size=n)])

    a, b = cells(pa, N_PER_POP), cells(pb, N_PER_POP)
    ia = rng.choice(N_PER_POP, N_PLANTED, replace=False)
    ib = rng.choice(N_PER_POP, N_PLANTED, replace=False)
    counts = np.vstack([a, b, a[ia] + b[ib]])
    ad = anndata.AnnData(X=sp.csr_matrix(counts.astype(np.float32)))
    ad.obs_names = names
    ad.var_names = [f"tile{i}" for i in range(N_TILES)]
    ad.write_zarr(path)


@pytest.fixture(scope="module")
def stores(tmp_path_factory):
    d = tmp_path_factory.mktemp("scdoublet_auto")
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
    _atac_store(d / "atac.zarr", names)
    return d, names


def test_detection(stores, tmp_path):
    d, _ = stores
    assert detect(d / "rna.zarr") == "rna"
    assert detect(d / "atac.zarr") == "atac"
    for bad in (d / "toy.h5", tmp_path / "missing.zarr"):
        with pytest.raises(SystemExit):
            detect(bad)


def test_single_rna_input_runs_the_rna_tool(stores, tmp_path):
    d, names = stores
    main(["-i", str(d / "rna.zarr"), "-o", str(tmp_path / "k.zarr"), "--seed", "3", "-p", "2"])
    lines = (tmp_path / "k.doublet_scores.tsv").read_text().splitlines()[1:]
    assert len(lines) == len(names)
    assert (tmp_path / "k.doublets.zarr").exists()


def test_single_atac_input_runs_the_atac_tool(stores, tmp_path):
    d, names = stores
    main(["-i", str(d / "atac.zarr"), "-o", str(tmp_path / "k.zarr"), "--seed", "3", "-p", "2", "--atac-args", "--n-pcs 10"])
    assert len((tmp_path / "k.doublet_scores.tsv").read_text().splitlines()) == len(names) + 1


def test_rna_plus_atac_runs_multiome(stores, tmp_path):
    d, names = stores
    out = tmp_path / "multi"
    main(["-i", str(d / "rna.zarr"), "-i", str(d / "atac.zarr"), "-o", str(out), "--seed", "3", "-p", "2",
          "--atac-args", "--n-pcs 10", "--mode", "any"])
    rows = [ln.split("\t") for ln in (out / "multiome.tsv").read_text().splitlines()[1:]]
    called = {r[0] for r in rows if r[6] == "true"}
    planted = {n for n in names if n.startswith("DBL")}
    assert len(called & planted) >= 0.8 * len(planted)
    kept_r, kept_a = anndata.read_zarr(out / "rna.zarr"), anndata.read_zarr(out / "atac.zarr")
    assert set(kept_r.obs_names) == set(kept_a.obs_names)  # both modalities drop the same barcodes
    assert not (set(kept_r.obs_names) & called)
    assert (out / "per_modality" / "rna.doublet_scores.tsv").exists()


def test_two_rna_inputs_are_rejected(stores, tmp_path):
    d, _ = stores
    with pytest.raises(SystemExit) as e:
        main(["-i", str(d / "rna.zarr"), "-i", str(d / "rna.zarr"), "-o", str(tmp_path / "o")])
    assert "one RNA and one ATAC" in str(e.value)


def test_amulet_needs_fragments(stores, tmp_path, capsys):
    d, _ = stores
    with pytest.raises(SystemExit):
        main(["-i", str(d / "atac.zarr"), "-o", str(tmp_path / "o.zarr"), "--atac-method", "amulet"])
    assert "--fragments" in capsys.readouterr().err


def test_min_fragments_needs_the_amulet_method(tmp_path):
    with pytest.raises(SystemExit) as e:
        main(["-i", str(tmp_path / "x.zarr"), "-o", str(tmp_path / "o.zarr"), "--min-fragments", "auto"])
    assert e.value.code == 2
