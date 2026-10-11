import pytest
import anndata
import mudata
from pathlib import Path
from scdeeptools import scmudata

def test_scmudata_integration(tmp_path):
    # Dummy ATAC (Zarr) + RNA (H5AD)
    adata_atac = anndata.AnnData(obs=anndata.AnnData(obs={'barcode': ['bc1']}).obs)
    adata_atac.write_zarr(tmp_path / "atac.zarr")
    
    adata_rna = anndata.AnnData(obs=anndata.AnnData(obs={'barcode': ['bc1']}).obs)
    adata_rna.write_h5ad(tmp_path / "rna.h5ad")
    
    # Run scMuData
    scmudata.main(["-a", str(tmp_path / "atac.zarr"), "-r", str(tmp_path / "rna.h5ad"), "-o", str(tmp_path / "test.h5mu")])
    
    # Check
    mdata = mudata.read_h5mu(tmp_path / "test.h5mu")
    assert "atac" in mdata.mod
    assert "rna" in mdata.mod
