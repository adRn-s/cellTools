"""cellTools.pairing: barcodes of every multiome input, the overlap check, the .h5mu split and the store import."""
import numpy as np
import pytest

anndata = pytest.importorskip("anndata")
pytest.importorskip("mudata")
pytest.importorskip("zarr")
import h5py  # noqa: E402
import mudata  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from cellTools import pairing  # noqa: E402


def _adata(names, genes=3):
    x = sp.csr_matrix(np.arange(len(names) * genes, dtype=np.float32).reshape(len(names), genes))
    return anndata.AnnData(x, obs=pd.DataFrame(index=names), var=pd.DataFrame(index=[f"g{i}" for i in range(genes)]))


RNA = ["AAA-1", "CCC-1", "GGG-1", "TTT-1"]
ATAC = ["CCC-1", "GGG-1", "TTT-1", "ACG-1"]


@pytest.fixture
def inputs(tmp_path):
    _adata(RNA).write_h5ad(tmp_path / "rna.h5ad")
    _adata(ATAC).write_zarr(tmp_path / "atac.zarr")
    mudata.MuData({"rna": _adata(RNA), "atac": _adata(ATAC)}).write_h5mu(tmp_path / "both.h5mu")
    with h5py.File(tmp_path / "10x.h5", "w") as f:
        f["matrix/barcodes"] = np.array([b.encode() for b in RNA])
    return tmp_path


def test_barcodes_of_every_format(inputs):
    assert pairing.barcodes(str(inputs / "10x.h5")) == RNA
    assert pairing.barcodes(str(inputs / "rna.h5ad")) == RNA
    assert pairing.barcodes(str(inputs / "atac.zarr")) == ATAC
    assert pairing.barcodes(str(inputs / "both.h5mu"), "atac") == ATAC


def test_whitelist_keeps_the_shared_barcodes_in_rna_order(inputs):
    out = inputs / "wl.txt"
    summary = pairing.whitelist(str(inputs / "rna.h5ad"), str(out), str(inputs / "atac.zarr"), 0.5)
    assert out.read_text().split() == ["CCC-1", "GGG-1", "TTT-1"]
    assert summary["both"] == 3 and summary["rna_only"] == 1 and summary["atac_only"] == 1


def test_whitelist_fails_below_the_minimum_overlap(inputs):
    with pytest.raises(SystemExit, match="below --min-overlap"):
        pairing.whitelist(str(inputs / "rna.h5ad"), str(inputs / "wl.txt"), str(inputs / "atac.zarr"), 0.9)


def test_a_barcode_suffix_mismatch_is_a_zero_overlap_failure(tmp_path):
    _adata(["AAA", "CCC"]).write_h5ad(tmp_path / "rna.h5ad")
    _adata(["AAA-1", "CCC-1"]).write_zarr(tmp_path / "atac.zarr")
    with pytest.raises(SystemExit, match="overlap 0 of 2"):
        pairing.whitelist(str(tmp_path / "rna.h5ad"), str(tmp_path / "wl.txt"), str(tmp_path / "atac.zarr"), 0.0)


def test_split_h5mu_then_import_store_keeps_the_whitelist_rows(inputs):
    pairing.split_h5mu(str(inputs / "both.h5mu"), str(inputs / "prep"))
    assert pairing.barcodes(str(inputs / "prep" / "rna.h5ad")) == RNA
    (inputs / "wl.txt").write_text("TTT-1\nCCC-1\n")
    assert pairing.import_store(str(inputs / "prep" / "atac.zarr"), str(inputs / "wl.txt"), str(inputs / "out.zarr")) == 2
    got = anndata.read_zarr(inputs / "out.zarr")
    assert list(got.obs_names) == ["TTT-1", "CCC-1"]
    assert got.X[0, 0] == _adata(ATAC).X[2, 0]
    assert pairing.split_h5mu(str(inputs / "both.h5mu"), str(inputs / "prep")) == {"skipped": "already split"}


def test_split_h5mu_names_a_missing_modality(tmp_path):
    mudata.MuData({"rna": _adata(RNA)}).write_h5mu(tmp_path / "rna_only.h5mu")
    with pytest.raises(SystemExit, match="atac missing"):
        pairing.split_h5mu(str(tmp_path / "rna_only.h5mu"), str(tmp_path / "prep"))
