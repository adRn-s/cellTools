import pytest
import anndata
from scdeeptools import scqc

def test_scqc_metrics(tmp_path):
    # Dummy AnnData
    adata = anndata.AnnData(obs=anndata.AnnData(obs={'barcode': ['bc1']}).obs)
    adata.write_zarr(tmp_path / "test.zarr")
    
    # Run scQC
    scqc.main(["-i", str(tmp_path / "test.zarr"), "-f", "dummy.frags"])
    
    # Check
    adata = anndata.read_zarr(tmp_path / "test.zarr")
    assert 'TSS_enrichment' in adata.obs
