#!/usr/bin/env python
"""Seed noise floor of cellCluster (cellTools) on the brain10k tutorial stores, for comparison with
sc10k/results/compare/noise_floor_A.tsv and r10k/results/noise_floor_R.tsv.

Graph is fixed (the store's own kNN graph, k=15, UMAP weights, produced by cellNeighbors); only the
cellCluster seed changes. Two settings:
  default   cellCluster defaults: --restarts 10 keeps the best-modularity of seeds s..s+9, so seeds are
            spaced 10 apart (0,10,20,30,40) to avoid shared restarts.
  single    --restarts 1, seeds 0..4: the raw Leiden run-to-run noise, comparable to the scanpy/Seurat runs.
Also: ARI of seed-0 labels against R and A leiden_r1_k15 on shared cells.

Usage: python seed_floor.py [WORK_DIR=tutorial_work] [OUT=seed_floor_cellTools.tsv]
Stores are copied to a temp dir first (cellCluster modifies in place).
"""
import itertools
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import zarr
from sklearn.metrics import adjusted_rand_score as ari

WORK = Path(sys.argv[1] if len(sys.argv) > 1 else "tutorial_work")
OUT = sys.argv[2] if len(sys.argv) > 2 else "seed_floor_cellTools.tsv"
BIO = Path(__file__).resolve().parents[3]
R_CL = pd.read_csv(BIO / "r10k/results/clusters.tsv.gz", sep="\t", index_col=0)
A_CL = pd.read_csv(BIO / "sc10k/results/A/clusters.tsv.gz", sep="\t", index_col=0)
SETTINGS = {"default": (10, [0, 10, 20, 30, 40]), "single": (1, [0, 1, 2, 3, 4])}
# store -> (graph key, R/A column with matching modality and k=15)
STORES = {"rna": ("neighbors_connectivities", "rna_leiden_r1_k15"),
          "atac": ("neighbors_connectivities", "atac_leiden_r1_k15"),
          "wnn": ("wnn_connectivities", "wnn_leiden_r1_k15")}

rows = []
with tempfile.TemporaryDirectory() as tmp:
    for name, (graph, ref_col) in STORES.items():
        store = Path(tmp) / f"{name}.zarr"
        shutil.copytree(WORK / f"{name}.zarr", store)
        for setting, (restarts, seeds) in SETTINGS.items():
            for s in seeds:
                subprocess.run(["cellCluster", "-i", str(store), "--graph", graph, "--seed", str(s),
                                "--restarts", str(restarts), "--key-added", f"{setting}_{s}", "-p", "16"],
                               check=True, capture_output=True)
        a = ad.read_zarr(zarr.open_group(str(store), mode="r", use_consolidated=False))
        for setting, (_, seeds) in SETTINGS.items():
            cols = [f"{setting}_{s}" for s in seeds]
            keep = np.all([(a.obs[c].notna() & (a.obs[c].astype(str) != "-1")).values for c in cols], axis=0)  # QC-failed cells: null (or "-1" in old stores)
            lab = a.obs.loc[keep, cols].astype(str)
            pair = [ari(lab[x], lab[y]) for x, y in itertools.combinations(cols, 2)]
            row = {"modality": name, "setting": setting, "n_cells": int(keep.sum()), "n_pairs": len(pair),
                   "ARI_min": min(pair), "ARI_mean": float(np.mean(pair)), "ARI_max": max(pair),
                   "n_clusters_min": int(lab.nunique().min()), "n_clusters_max": int(lab.nunique().max())}
            for tool, cl in (("R", R_CL), ("A", A_CL)):
                if ref_col not in cl:
                    continue
                ref = cl[ref_col].dropna()
                shared = lab.index.intersection(ref.index)
                v = [ari(ref.loc[shared].astype(str), lab.loc[shared, c]) for c in cols]
                row[f"ARI_vs_{tool}_mean"] = float(np.mean(v))
                row[f"ARI_vs_{tool}_n"] = len(shared)
            rows.append(row)

out = pd.DataFrame(rows).round(4)
out.to_csv(OUT, sep="\t", index=False)
print(out.to_string())
