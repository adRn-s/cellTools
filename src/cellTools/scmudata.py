"""scMuData: consolidate ATAC (Zarr) and RNA (H5AD) into a MuData object.

Aligns barcodes across modalities (inner or outer join) and records a
barcode summary in ``mdata.uns['barcode_summary']``.

Outer join: barcodes missing from a modality are added as zero-count rows.
"""

import argparse

import anndata
import mudata
import numpy as np
import pandas as pd
import scipy.sparse as sp


def _reindex(adata: anndata.AnnData, new_names: list[str]) -> anndata.AnnData:
    """Reindex AnnData to new_names, adding zero rows for missing barcodes."""
    if list(adata.obs_names) == new_names:
        return adata.copy()

    # Build X in new_names order
    X_new = []
    obs_new = []
    for name in new_names:
        if name in adata.obs_names:
            idx = adata.obs_names.get_loc(name)
            X_new.append(adata.X[idx])
            obs_new.append(adata.obs.iloc[idx])
        else:
            X_new.append(sp.csr_matrix((1, adata.n_vars)) if sp.issparse(adata.X)
                        else np.zeros(adata.n_vars, dtype=adata.X.dtype))
            obs_new.append(pd.Series(dtype=object, name=name))

    if sp.issparse(adata.X):
        X_stacked = sp.vstack(X_new, format="csr")
    else:
        X_stacked = np.vstack(X_new)

    obs_df = pd.DataFrame(obs_new, index=new_names)
    obs_df.index.name = "barcode"

    return anndata.AnnData(X=X_stacked, obs=obs_df, var=adata.var.copy(),
                           uns=adata.uns.copy(), obsm=adata.obsm.copy())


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
    p = argparse.ArgumentParser(prog="scMuData", description="Consolidate ATAC and RNA into MuData.")
    p.add_argument("-a", "--atac", required=True, help="ATAC Zarr (scCountMatrix output)")
    p.add_argument("-r", "--rna", required=True, help="RNA H5AD (Scanpy output)")
    p.add_argument("-o", "--output", required=True, help="Output .h5mu")
    p.add_argument("--join", choices=["inner", "outer"], default="inner",
                   help="Barcode join strategy (default: inner)")

    args = p.parse_args(argv)

    adata_atac = anndata.read_zarr(args.atac)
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