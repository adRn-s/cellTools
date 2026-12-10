"""cellDoublet-multiome CLI: combine hand-made RNA and ATAC score tables and split two small stores."""
import subprocess

import numpy as np
import pytest
import scipy.sparse as sp

from cellTools.celldoublet_multiome import _find

anndata = pytest.importorskip("anndata")

HEAD = "barcode\tdoublet_score\tpredicted_doublet\n"
# barcode: (rna score, rna flag, atac score, atac flag); c6 is missing from ATAC, c7 only in ATAC,
# c5 is unscored (NaN) in ATAC.
RNA = {"c0": (0.9, True), "c1": (0.8, True), "c2": (0.1, False), "c3": (0.2, False), "c4": (0.05, False),
       "c5": (0.3, False), "c6": (0.95, True)}
ATAC = {"c0": (0.7, True), "c1": (0.1, False), "c2": (0.6, True), "c3": (0.2, False), "c4": (0.01, False),
        "c5": (float("nan"), False), "c7": (0.5, True)}


def _tsv(path, d):
    path.write_text(HEAD + "".join(f"{k}\t{v[0]}\t{'true' if v[1] else 'false'}\n" for k, v in d.items()))


def _store(path, names):
    ad = anndata.AnnData(X=sp.csr_matrix(np.ones((len(names), 3), dtype=np.float32)))
    ad.obs_names = names
    ad.var_names = ["a", "b", "c"]
    ad.write_zarr(path)


def _run(tmp_path, *extra):
    _tsv(tmp_path / "rna.tsv", RNA)
    _tsv(tmp_path / "atac.tsv", ATAC)
    return subprocess.run(
        [_find(), "--rna-scores", str(tmp_path / "rna.tsv"), "--atac-scores", str(tmp_path / "atac.tsv"),
         "-o", str(tmp_path / "multi.tsv"), *extra],
        check=False, capture_output=True, text=True,
    )


def _calls(tmp_path):
    rows = [ln.split("\t") for ln in (tmp_path / "multi.tsv").read_text().splitlines()[1:]]
    return {r[0]: r[6] == "true" for r in rows}


def test_any_and_both_modes(tmp_path):
    r = _run(tmp_path, "--mode", "any")
    assert r.returncode == 0, r.stderr
    assert {k for k, v in _calls(tmp_path).items() if v} == {"c0", "c1", "c2", "c6", "c7"}
    r = _run(tmp_path, "--mode", "both")
    assert {k for k, v in _calls(tmp_path).items() if v} == {"c0"}
    assert "7 scored in both" not in r.stderr and "5 scored in both" in r.stderr


def test_rank_mode_flags_top_fraction(tmp_path):
    r = _run(tmp_path, "--mode", "rank", "--expected-doublet-rate", "0.25")
    assert r.returncode == 0, r.stderr
    assert sum(_calls(tmp_path).values()) == 2  # round(0.25 * 8 barcodes)


def test_stores_are_split_by_the_call(tmp_path):
    _store(tmp_path / "rna.zarr", [f"c{i}" for i in range(7)] + ["x"])
    r = _run(tmp_path, "--mode", "any", "--rna-store", str(tmp_path / "rna.zarr"),
             "--rna-output", str(tmp_path / "rna_kept.zarr"))
    assert r.returncode == 0, r.stderr
    kept = anndata.read_zarr(tmp_path / "rna_kept.zarr")
    dbl = anndata.read_zarr(tmp_path / "rna_kept.doublets.zarr")
    assert set(dbl.obs_names) == {"c0", "c1", "c2", "c6"}
    assert set(kept.obs_names) == {"c3", "c4", "c5", "x"}  # x is in neither table: kept
    assert "1 cells" in r.stderr and "neither" in r.stderr


def test_bad_header_is_rejected(tmp_path):
    _tsv(tmp_path / "atac.tsv", ATAC)
    (tmp_path / "rna.tsv").write_text("a\tb\nc0\t1\n")
    r = subprocess.run([_find(), "--rna-scores", str(tmp_path / "rna.tsv"), "--atac-scores", str(tmp_path / "atac.tsv"),
                        "-o", str(tmp_path / "m.tsv")], check=False, capture_output=True, text=True)
    assert r.returncode != 0 and "not a doublet_scores.tsv" in r.stderr
