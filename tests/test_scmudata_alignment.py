"""Row-alignment regression tests for scMuData._reindex: X and obsm must follow the barcode order."""
import anndata
import numpy as np
import pandas as pd
import pytest

from cellTools import scmudata


def _adata(barcodes, emb):
    """X row i = [i, i, i] (distinct per row); obsm['X_pca'] row i = emb[barcodes[i]]."""
    n = len(barcodes)
    X = np.repeat(np.arange(n, dtype=np.float32)[:, None], 3, axis=1)
    a = anndata.AnnData(
        X=X,
        obs=pd.DataFrame(index=pd.Index(barcodes, name="barcode")),
        var=pd.DataFrame(index=["v0", "v1", "v2"]),
    )
    a.obsm["X_pca"] = np.array([[emb[b]] for b in barcodes], dtype=float)
    return a


def _check(aligned, names, source, emb):
    """Every row must carry its own barcode's X and obsm values (checked against source, not index math)."""
    assert list(aligned.obs_names) == names
    for i, b in enumerate(names):
        src_row = list(source.obs_names).index(b) if b in source.obs_names else None
        if src_row is None:
            assert np.all(aligned.X[i] == 0)
            assert np.isnan(aligned.obsm["X_pca"][i, 0])
        else:
            assert np.all(aligned.X[i] == source.X[src_row]), b
            assert aligned.obsm["X_pca"][i, 0] == emb[b], b


EMB = {"a": 10.0, "b": 20.0, "c": 30.0, "d": 40.0}


def test_reorder_keeps_obsm_aligned():
    atac = _adata(["c", "a", "b"], EMB)
    rna = _adata(["a", "b", "c"], EMB)
    a, r, _ = scmudata._align(atac, rna, "inner")
    _check(a, ["a", "b", "c"], atac, EMB)
    _check(r, ["a", "b", "c"], rna, EMB)


def test_inner_with_dropped_barcode_keeps_obsm_aligned():
    atac = _adata(["d", "c", "a", "b"], EMB)
    rna = _adata(["b", "a", "c"], EMB)
    a, r, _ = scmudata._align(atac, rna, "inner")
    _check(a, ["a", "b", "c"], atac, EMB)
    _check(r, ["a", "b", "c"], rna, EMB)


def test_outer_pads_missing_rows_with_nan_obsm():
    atac = _adata(["c", "a"], EMB)
    rna = _adata(["b", "a"], EMB)
    a, r, _ = scmudata._align(atac, rna, "outer")
    _check(a, ["a", "b", "c"], atac, EMB)
    _check(r, ["a", "b", "c"], rna, EMB)
    # b is missing from ATAC: its embedding must be NaN, not a neighbour's value
    assert np.isnan(a.obsm["X_pca"][1, 0])


def test_obsp_and_layers_follow_row_order():
    atac = _adata(["c", "a", "b"], EMB)
    atac.obsp["connectivities"] = np.array([[0, 1, 0], [1, 0, 2], [0, 2, 0]], dtype=float)
    atac.layers["raw"] = atac.X.copy() * 10
    rna = _adata(["a", "b", "c"], EMB)
    a, _, _ = scmudata._align(atac, rna, "inner")
    # old order c,a,b -> new a,b,c: (a,b) = old[a,b] = 2 (old row 1, col 2)
    assert a.obsp["connectivities"][0, 1] == 2
    assert a.obsp["connectivities"][2, 0] == 1  # (b,c) = old (b,c)
    assert np.all(a.layers["raw"][:, 0] == a.X[:, 0] * 10)
