"""Gate test for cellMuData: validate join logic and barcode summary."""
import anndata
import mudata
import numpy as np
import pandas as pd
import pytest

from cellTools import cellmudata


def _make_atac(barcodes, n_vars=10):
    X = np.random.poisson(2, size=(len(barcodes), n_vars)).astype(np.float32)
    return anndata.AnnData(
        X=X,
        obs=pd.DataFrame(index=pd.Index(barcodes, name="barcode")),
        var=pd.DataFrame(index=[f"peak_{i}" for i in range(n_vars)]),
    )


def _make_rna(barcodes, n_genes=20):
    X = np.random.poisson(5, size=(len(barcodes), n_genes)).astype(np.float32)
    return anndata.AnnData(
        X=X,
        obs=pd.DataFrame(index=pd.Index(barcodes, name="barcode")),
        var=pd.DataFrame(index=[f"gene_{i}" for i in range(n_genes)]),
    )


def test_cellmudata_inner_join(tmp_path):
    """Inner join: only common barcodes retained."""
    atac = _make_atac(["bc1", "bc2", "bc3"])
    rna = _make_rna(["bc2", "bc3", "bc4"])

    atac.write_zarr(tmp_path / "atac.zarr")
    rna.write_h5ad(tmp_path / "rna.h5ad")

    cellmudata.main([
        "-a", str(tmp_path / "atac.zarr"),
        "-r", str(tmp_path / "rna.h5ad"),
        "-o", str(tmp_path / "out.h5mu"),
        "--join", "inner"
    ])

    mdata = mudata.read_h5mu(tmp_path / "out.h5mu")
    assert mdata.mod["atac"].n_obs == 2  # bc2, bc3
    assert mdata.mod["rna"].n_obs == 2
    assert list(mdata.mod["atac"].obs_names) == ["bc2", "bc3"]
    assert list(mdata.mod["rna"].obs_names) == ["bc2", "bc3"]

    summary = mdata.uns["barcode_summary"]
    assert summary["join"] == "inner"
    assert summary["atac_total"] == 3
    assert summary["rna_total"] == 3
    assert summary["both"] == 2
    assert summary["atac_only"] == 1  # bc1
    assert summary["rna_only"] == 1   # bc4


def test_cellmudata_outer_join(tmp_path):
    """Outer join: all barcodes, zero-filled where missing."""
    atac = _make_atac(["bc1", "bc2"])
    rna = _make_rna(["bc2", "bc3"])

    atac.write_zarr(tmp_path / "atac.zarr")
    rna.write_h5ad(tmp_path / "rna.h5ad")

    cellmudata.main([
        "-a", str(tmp_path / "atac.zarr"),
        "-r", str(tmp_path / "rna.h5ad"),
        "-o", str(tmp_path / "out.h5mu"),
        "--join", "outer"
    ])

    mdata = mudata.read_h5mu(tmp_path / "out.h5mu")
    assert mdata.mod["atac"].n_obs == 3  # bc1, bc2, bc3
    assert mdata.mod["rna"].n_obs == 3
    assert list(mdata.mod["atac"].obs_names) == ["bc1", "bc2", "bc3"]
    assert list(mdata.mod["rna"].obs_names) == ["bc1", "bc2", "bc3"]

    # Check zero-filling for missing barcodes
    assert np.all(mdata.mod["atac"].X[mdata.mod["atac"].obs_names == "bc3"] == 0)
    assert np.all(mdata.mod["rna"].X[mdata.mod["rna"].obs_names == "bc1"] == 0)

    summary = mdata.uns["barcode_summary"]
    assert summary["join"] == "outer"
    assert summary["atac_total"] == 2
    assert summary["rna_total"] == 2
    assert summary["both"] == 1  # bc2
    assert summary["atac_only"] == 1  # bc1
    assert summary["rna_only"] == 1   # bc3


def test_cellmudata_integration(tmp_path):
    """Smoke test: CLI runs and produces valid MuData."""
    atac = _make_atac(["bc1"])
    rna = _make_rna(["bc1"])

    atac.write_zarr(tmp_path / "atac.zarr")
    rna.write_h5ad(tmp_path / "rna.h5ad")

    cellmudata.main(["-a", str(tmp_path / "atac.zarr"), "-r", str(tmp_path / "rna.h5ad"),
                   "-o", str(tmp_path / "test.h5mu")])

    mdata = mudata.read_h5mu(tmp_path / "test.h5mu")
    assert "atac" in mdata.mod
    assert "rna" in mdata.mod
    assert "barcode_summary" in mdata.uns

def test_cellmudata_real_pbmc(tmp_path):
    """chr21 tiles ATAC + full PBMC RNA: barcode counts must equal plain set arithmetic."""
    import subprocess
    import warnings
    from pathlib import Path

    import scanpy as sc

    root = Path(__file__).resolve().parent.parent
    d = root / "data/pbmc_granulocyte_sorted_3k"
    rna_h5 = d / "pbmc_granulocyte_sorted_3k_filtered_feature_bc_matrix.h5"
    if not rna_h5.exists():
        pytest.skip("PBMC data not available")
    atac = tmp_path / "atac.zarr"
    subprocess.run([str(root / ".venv/bin/cellCountMatrix-atac"), "-i", str(d / "chr21_cells.fragments.tsv.gz"),
                    "-o", str(atac), "--chrom-sizes", str(root / "data/reference/GRCh38.chrom.sizes"),
                    "--bins", "500"], check=True)
    with warnings.catch_warnings():  # 10x gene symbols repeat; cellMuData makes them unique
        warnings.filterwarnings("ignore", message="Variable names are not unique")
        rna = sc.read_10x_h5(rna_h5)
    rna.write_h5ad(tmp_path / "rna.h5ad")

    a_bcs = set(anndata.read_zarr(atac).obs_names)
    r_bcs = set(rna.obs_names)
    for join, n in (("inner", len(a_bcs & r_bcs)), ("outer", len(a_bcs | r_bcs))):
        out = tmp_path / f"{join}.h5mu"
        cellmudata.main(["-a", str(atac), "-r", str(tmp_path / "rna.h5ad"), "-o", str(out), "--join", join])
        m = mudata.read_h5mu(out)
        assert m.mod["atac"].n_obs == m.mod["rna"].n_obs == n
        s = m.uns["barcode_summary"]
        assert (s["both"], s["atac_only"], s["rna_only"]) == (len(a_bcs & r_bcs), len(a_bcs - r_bcs), len(r_bcs - a_bcs))
