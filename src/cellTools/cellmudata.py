"""cellMuData: consolidate ATAC (Zarr) and RNA (H5AD) into a MuData object.

Aligns barcodes across modalities (inner or outer join) and records a
barcode summary in ``mdata.uns['barcode_summary']``.

Outer join: barcodes missing from a modality are added as zero-count rows.
"""

import argparse
import warnings

import anndata
import mudata
import numpy as np
import pandas as pd
import scipy.sparse as sp


def _take(arr, rows: np.ndarray, fill):
    """Select ``rows`` along axis 0; rows equal to -1 become ``fill`` (0 for counts, NaN for embeddings)."""
    missing = rows < 0
    safe = np.where(missing, 0, rows)
    if sp.issparse(arr):
        out = arr.tocsr()[safe]
        if missing.any():
            out = out.tolil()
            out[missing] = 0
            out = out.tocsr()
        return out
    out = np.asarray(arr)[safe]
    if missing.any():
        if np.issubdtype(out.dtype, np.integer) or np.issubdtype(out.dtype, np.bool_):
            out = out.astype(float)
        out[missing] = fill
    return out


def _reindex(adata: anndata.AnnData, new_names: list[str]) -> anndata.AnnData:
    """Reindex AnnData rows to new_names. Missing barcodes get zero counts (X, layers), NaN (obsm) and no obsp edges."""
    if list(adata.obs_names) == new_names:
        return adata.copy()

    rows = np.array([adata.obs_names.get_loc(n) if n in adata.obs_names else -1 for n in new_names])
    missing = rows < 0

    obs = adata.obs.iloc[np.where(missing, 0, rows)].copy()
    obs.index = pd.Index(new_names, name="barcode")
    if missing.any():
        obs.iloc[np.where(missing)[0]] = np.nan
        obs = obs.infer_objects()
    obs.index.name = "barcode"

    safe = np.where(missing, 0, rows)
    obsm = {k: _take(v, rows, np.nan) for k, v in adata.obsm.items()}
    layers = {k: _take(v, rows, 0) for k, v in adata.layers.items()}
    obsp = {}
    for k, v in adata.obsp.items():
        sub = v.tocsr()[safe][:, safe] if sp.issparse(v) else np.asarray(v)[np.ix_(safe, safe)]
        if missing.any():
            if sp.issparse(sub):
                sub = sub.tolil()
                sub[missing, :] = 0
                sub[:, missing] = 0
                sub = sub.tocsr()
            else:
                sub = sub.astype(float)
                sub[missing, :] = np.nan
                sub[:, missing] = np.nan
        obsp[k] = sub

    out = anndata.AnnData(
        X=_take(adata.X, rows, 0),
        obs=obs,
        var=adata.var.copy(),
        uns=adata.uns.copy(),
        obsm=obsm,
        obsp=obsp,
    )
    for k, v in layers.items():
        out.layers[k] = v
    return out


def _align(atac: anndata.AnnData, rna: anndata.AnnData, join: str) -> tuple[anndata.AnnData, anndata.AnnData, dict]:
    """Align barcode indices of the two modalities.

    Returns (aligned_atac, aligned_rna, summary) with summary =
    {"atac_total": int, "rna_total": int, "both": int, "atac_only": int, "rna_only": int, "join": str}.
    """
    atac_bcs = set(atac.obs_names)
    rna_bcs = set(rna.obs_names)

    if join == "inner":
        common = sorted(atac_bcs & rna_bcs)
    elif join == "outer":
        common = sorted(atac_bcs | rna_bcs)
    else:
        raise ValueError(f"Unknown join: {join!r}")

    atac_aligned = _reindex(atac, common)
    rna_aligned = _reindex(rna, common)

    summary = {
        "atac_total": len(atac_bcs),
        "rna_total": len(rna_bcs),
        "both": len(atac_bcs & rna_bcs),
        "atac_only": len(atac_bcs - rna_bcs),
        "rna_only": len(rna_bcs - atac_bcs),
        "join": join,
    }
    return atac_aligned, rna_aligned, summary


def main(argv=None):
    p = argparse.ArgumentParser(prog="cellMuData", description="Consolidate ATAC and RNA into MuData.")
    p.add_argument("-a", "--atac", required=True, help="ATAC Zarr (cellCountMatrix-atac output)")
    p.add_argument("-r", "--rna", required=True, help="RNA H5AD (Scanpy output)")
    p.add_argument("-o", "--output", required=True, help="Output .h5mu")
    p.add_argument("--join", choices=["inner", "outer"], default="inner",
                   help="Barcode join strategy (default: inner)")

    args = p.parse_args(argv)

    adata_atac = anndata.read_zarr(args.atac)
    with warnings.catch_warnings():  # duplicate gene symbols are made unique right below
        warnings.filterwarnings("ignore", message="Variable names are not unique")
        adata_rna = anndata.read_h5ad(args.rna)
    adata_rna.var_names_make_unique()  # 10x gene symbols repeat; MuData warns otherwise

    atac_aligned, rna_aligned, summary = _align(adata_atac, adata_rna, args.join)

    mdata = mudata.MuData({"atac": atac_aligned, "rna": rna_aligned})
    mdata.uns["barcode_summary"] = summary

    mdata.write_h5mu(args.output)
    print(f"Consolidated MuData saved to {args.output}")
    print(f"Barcode summary: {summary}")


if __name__ == "__main__":
    main()