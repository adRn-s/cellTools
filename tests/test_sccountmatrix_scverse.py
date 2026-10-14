"""scverse compatibility of scCountMatrix output (mandatory): AnnData/Zarr, h5ad, scanpy, SnapATAC2, MuData."""

import subprocess
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
sp = pytest.importorskip("scipy.sparse")
anndata = pytest.importorskip("anndata")

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / ".venv/bin/scCountMatrix"
FRAG = ROOT / "data/pbmc_granulocyte_sorted_3k/chr21_cells.fragments.tsv.gz"
SIZES = ROOT / "data/reference/GRCh38.chrom.sizes"

pytestmark = pytest.mark.skipif(
    not (BIN.exists() and FRAG.exists() and SIZES.exists()), reason="binary or chr21 data missing"
)


@pytest.fixture(scope="module", params=["archr", "snapatac2"])
def adata(request, tmp_path_factory):
    out = tmp_path_factory.mktemp("sv") / "o.zarr"
    cmd = [str(BIN), "-i", str(FRAG), "-o", str(out), "--chrom-sizes", str(SIZES), "--contigs", "chr21", "-p", "2"]
    subprocess.run([*cmd, "--standard", request.param], check=True, capture_output=True)
    return anndata.read_zarr(out)


def test_anndata_contract(adata):
    assert sp.isspmatrix_csr(adata.X)
    assert adata.X.dtype == np.uint32
    assert adata.obs_names.is_unique and adata.var_names.is_unique
    assert adata.X.shape == (adata.n_obs, adata.n_vars)
    assert adata.X.nnz > 0 and adata.X.min() >= 0


def test_h5ad_round_trip(adata, tmp_path):
    adata.write_h5ad(tmp_path / "x.h5ad")
    back = anndata.read_h5ad(tmp_path / "x.h5ad")
    assert (back.X != adata.X).nnz == 0
    assert list(back.obs_names) == list(adata.obs_names)
    assert back.uns["standard"] == adata.uns["standard"]


def test_scanpy_pipeline(adata):
    sc = pytest.importorskip("scanpy")
    b = adata.copy()
    sc.pp.normalize_total(b)
    sc.pp.log1p(b)
    sc.pp.pca(b, n_comps=10)
    assert b.obsm["X_pca"].shape == (b.n_obs, 10)


def test_snapatac2_consumes_output(adata):
    snap = pytest.importorskip("snapatac2")
    b = adata.copy()
    snap.pp.select_features(b, n_features=500)
    snap.tl.spectral(b, n_comps=10)
    assert b.obsm["X_spectral"].shape == (b.n_obs, 10)


def test_mudata_round_trip(adata, tmp_path):
    mudata = pytest.importorskip("mudata")
    m = mudata.MuData({"atac": adata})
    m.write_h5mu(tmp_path / "m.h5mu")
    assert mudata.read_h5mu(tmp_path / "m.h5mu")["atac"].shape == adata.shape
