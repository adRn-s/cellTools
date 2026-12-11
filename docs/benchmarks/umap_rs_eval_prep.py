"""Inputs for the umap-rs evaluation: three cellRNA stores with X_pca, exact kNN graphs and Leiden clusters.

  brain10k  10x GEM-X Multiome human brain, RNA (10,043 cells after QC). Copy of the like_for_like own_rna.zarr
            (cellRNA --n-hvg 2000 --n-pcs 50), labels = Azimuth coarse_cell_type.
  bmmc      NeurIPS 2021 BMMC multiome, RNA, 20,000 random cells (seed 0, same subset as scrna_auto_prep.py),
            labels = cell_type. Built from layers['counts'] with cellQC-rna / cellRNA.
  pbmc3k    10x PBMC 3k, raw counts, 2,700 cells (no labels, Leiden clusters only).

Per store: obsm/X_pca, obsp/ct15_{distances,connectivities} (cellNeighbors -k 15: self + 15 neighbours, 16 columns,
the scanpy n_neighbors=16 graph), obsp/ct49_* (50 columns, for the n_neighbors sweep: the first n columns of a row
are the n nearest, self first), obs/leiden (cellCluster on ct15_connectivities, resolution 1.0).
Datasets are read in place; only these derived stores are written (to WORK, default $TMPDIR/umaprs/stores).

  python docs/benchmarks/umap_rs_eval_prep.py [WORK] --bin-dir $TMPDIR/cargo-target-ci/release
"""
import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

D = Path.home() / "bioinfo" / "scdeeptools" / "data"
ap = argparse.ArgumentParser()
ap.add_argument("work", nargs="?", default=str(Path(os.environ.get("TMPDIR", "/tmp")) / "umaprs" / "stores"))
ap.add_argument("--bin-dir", default=str(Path(os.environ.get("TMPDIR", "/tmp")) / "cargo-target-ci" / "release"))
ap.add_argument("-p", "--threads", type=int, default=16)
ap.add_argument("--only", nargs="*", default=["brain10k", "bmmc", "pbmc3k"], help="also: bmmc69k (all 69,249 BMMC cells, timing/scaling only)")
a = ap.parse_args()
W = Path(a.work)
W.mkdir(parents=True, exist_ok=True)
BIN = Path(a.bin_dir)


def run(tool, *args):
    cmd = [str(BIN / tool), *map(str, args)]
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def write10x(path, m, barcodes, names):
    m = sp.csc_matrix(m).astype(np.int32)  # genes x cells
    m.sort_indices()
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("data", data=m.data)
        g.create_dataset("indices", data=m.indices.astype(np.int64))
        g.create_dataset("indptr", data=m.indptr.astype(np.int64))
        g.create_dataset("shape", data=np.array(m.shape, dtype=np.int32))
        g.create_dataset("barcodes", data=np.array([b.encode() for b in barcodes]))
        ft = g.create_group("features")
        ft.create_dataset("id", data=np.array([s.encode() for s in names]))
        ft.create_dataset("name", data=np.array([s.encode() for s in names]))
        ft.create_dataset("feature_type", data=np.array([b"Gene Expression"] * len(names)))


def graphs(store):
    run("cellNeighbors-rs", "-i", store, "-k", 15, "--key", "ct15", "-p", a.threads)
    run("cellNeighbors-rs", "-i", store, "-k", 49, "--key", "ct49", "-p", a.threads)
    run("cellCluster-rs", "-i", store, "--graph", "ct15_connectivities", "--key-added", "leiden", "-p", a.threads)


def from_counts(name, m_genes_cells, barcodes, genes, mt="MT-"):
    h5 = W / f"{name}.h5"
    write10x(h5, m_genes_cells, barcodes, genes)
    qc, out = W / f"{name}.qc.zarr", W / f"{name}.zarr"
    for p in (qc, out):
        shutil.rmtree(p, ignore_errors=True)
    run("cellQC-rna-rs", "-i", h5, "-o", qc, "--mt-prefix", mt)
    run("cellRNA-rs", "-i", qc, "-o", out, "--n-hvg", 2000, "--n-pcs", 50, "-p", a.threads)
    shutil.rmtree(qc, ignore_errors=True)
    h5.unlink()
    graphs(out)


if "brain10k" in a.only:
    out = W / "brain10k.zarr"
    shutil.rmtree(out, ignore_errors=True)
    shutil.copytree(D / "like_for_like" / "own_rna.zarr", out)  # 10 MB, cellNeighbors writes in place
    graphs(out)
    ct = pd.read_csv(D / "brain10k" / "extracted" / "cell_types" / "Azimuth" / "cell_types.csv")
    ct[["barcode", "coarse_cell_type"]].rename(columns={"coarse_cell_type": "label"}).to_csv(W / "brain10k.labels.tsv", sep="\t", index=False)

if "bmmc" in a.only:
    ad = anndata.read_h5ad(D / "bmmc" / "GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad", backed="r")
    gex = (ad.var["feature_types"] == "GEX").values
    idx = np.sort(np.random.default_rng(0).choice(ad.n_obs, 20000, replace=False))
    sub = ad[idx, gex].to_memory()
    from_counts("bmmc", sub.layers["counts"].T, sub.obs_names.tolist(), sub.var_names.tolist())
    pd.DataFrame(dict(barcode=sub.obs_names, label=sub.obs["cell_type"].astype(str).values)).to_csv(W / "bmmc.labels.tsv", sep="\t", index=False)

if "bmmc69k" in a.only:
    ad = anndata.read_h5ad(D / "bmmc" / "GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad", backed="r")
    gex = (ad.var["feature_types"] == "GEX").values
    sub = ad[:, gex].to_memory()
    from_counts("bmmc69k", sub.layers["counts"].T, sub.obs_names.tolist(), sub.var_names.tolist())
    pd.DataFrame(dict(barcode=sub.obs_names, label=sub.obs["cell_type"].astype(str).values)).to_csv(W / "bmmc69k.labels.tsv", sep="\t", index=False)

if "pbmc3k" in a.only:
    ad = anndata.read_h5ad(D / "pbmc3k_raw.h5ad")
    from_counts("pbmc3k", ad.X.T, ad.obs_names.tolist(), ad.var_names.tolist())
print("done", W)
