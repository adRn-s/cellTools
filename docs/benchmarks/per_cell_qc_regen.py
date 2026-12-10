#!/usr/bin/env python
"""Rebuild per_cell_qc.csv.gz (per-cell FRiP / TSS enrichment of cellTools and SnapATAC2) after bench.py.

    python docs/benchmarks/per_cell_qc_regen.py    (from the repo root; reads data/brain10k_work/{wg_tiles.zarr,snap_qc.csv})

Columns: scdt_FRiP, snap_FRiP, scdt_TSSE, snap_TSSE, n_fragments (the first four keep the pre-rename `scdt_` prefix, which brain10k_vs_scverse.ipynb reads).
"""
from pathlib import Path

import anndata as ad
import pandas as pd

W = Path("data/brain10k_work")
HERE = Path(__file__).resolve().parent
mine = ad.read_zarr(W / "wg_tiles.zarr").obs
snap = pd.read_csv(W / "snap_qc.csv", index_col=0).reindex(mine.index)
out = pd.DataFrame({
    "scdt_FRiP": mine["FRiP"], "snap_FRiP": snap["FRiP"],
    "scdt_TSSE": mine["TSS_enrichment"], "snap_TSSE": snap["TSS_enrichment"],
    "n_fragments": mine["n_fragments"],
})
out.to_csv(HERE / "per_cell_qc.csv.gz")
print(out.shape, out.corr().round(4).loc[["scdt_FRiP", "scdt_TSSE"], ["snap_FRiP", "snap_TSSE"]].to_string())
