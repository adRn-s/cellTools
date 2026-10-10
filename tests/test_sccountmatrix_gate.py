"""Phase 2 gate (b): scCountMatrix output equals the independent ArchR-transcribed reference.

Runs on the real chr21 slice (docs/DATA.md). Skipped when the binary or data are absent.
Build first: `cargo build --manifest-path rust/Cargo.toml`.
"""
import subprocess
from pathlib import Path

import pytest

from reference_counts import reference_counts

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "rust/target/debug/scCountMatrix"
FRAG = ROOT / "data/pbmc_granulocyte_sorted_3k/chr21_cells.fragments.tsv.gz"
SIZES = ROOT / "data/reference/GRCh38.chrom.sizes"

pytestmark = pytest.mark.skipif(
    not (BIN.exists() and FRAG.exists() and SIZES.exists()), reason="binary or chr21 data missing"
)


def _run(tmp_path, *extra):
    out = tmp_path / "o.zarr"
    subprocess.run(
        [str(BIN), "-i", str(FRAG), "-o", str(out), "--chrom-sizes", str(SIZES), "-p", "2", *extra],
        check=True, capture_output=True,
    )
    return out


def _got(out):
    anndata = pytest.importorskip("anndata")
    a = anndata.read_zarr(out)
    coo, obs, var = a.X.tocoo(), a.obs_names.to_numpy(), a.var_names.to_numpy()
    got = {}
    for i, j, v in zip(coo.row, coo.col, coo.data):
        c, r = var[j].split(":")
        got[(obs[i], c, int(r.split("-")[0]) // 500)] = int(v)
    return a, got


def _sizes():
    return [(n, int(l)) for n, l in (x.split("\t") for x in SIZES.read_text().splitlines())]


def test_counts_equal_reference(tmp_path):
    a, got = _got(_run(tmp_path))
    assert dict(reference_counts(FRAG, _sizes(), {"chr21"})) == got
    assert a.X.dtype.name == "uint32" and a.uns["binarized"] is False


def test_binarize_gives_ones_and_same_pattern(tmp_path):
    a, got = _got(_run(tmp_path, "--binarize"))
    ref = reference_counts(FRAG, _sizes(), {"chr21"})
    assert set(got) == set(ref) and set(got.values()) == {1}
    assert a.uns["binarized"] is True
