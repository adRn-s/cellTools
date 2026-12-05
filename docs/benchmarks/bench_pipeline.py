#!/usr/bin/env python
"""End-to-end brain10k benchmark: RNA, ATAC and multiome WNN with the cellTools Rust CLIs.

Every step runs under /usr/bin/time (wall, user+sys CPU, max RSS). After each repeat the
cluster metrics are computed against the Azimuth broad labels.

    uv run python docs/benchmarks/bench_pipeline.py --threads 16 --repeats 2 [--atac-features tiles]

ATAC features: peaks (default, the Cell Ranger peak set used by sc10k/r10k) or 5 kb tiles. Peak runs are
analysis `atac`; tile runs are `atac_tiles`, so both can share one results file.

Outputs (docs/benchmarks/): pipeline_results.tsv (per step and repeat) and
pipeline_metrics.tsv (cells, clusters, silhouette, ARI per repeat).
"""
import argparse
import csv
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import zarr
from sklearn.metrics import (
    adjusted_mutual_info_score,
    adjusted_rand_score,
    f1_score,
    silhouette_score,
)

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "rust" / "target" / "release"
DATA = ROOT / "data" / "brain10k"
PFX = DATA / "10k_Human_Brain_MO_gemx_"
REF = DATA / "reference"  # from docs/tutorials/make_brain10k_data.py
AZIMUTH = DATA / "extracted" / "cell_types" / "Azimuth" / "cell_types.csv"
RNA_PCS = 30  # PCs used for the RNA kNN graph (sc10k setting); silhouette uses all 50
BROAD_F1 = ["Glial", "Neuron", "Immune"]  # Azimuth broad classes scored by macro-F1 (rarer classes excluded)

# cellQC-atac writes a TSV; cellSpectral-atac reads the gate, obs/pass_qc, from the store.
MERGE_QC = """
import sys, shutil, anndata as ad, pandas as pd, zarr
store, tsv = sys.argv[1:]
a = ad.read_zarr(zarr.open_group(store, mode="r", use_consolidated=False))
qc = pd.read_csv(tsv, sep="\\t", index_col="barcode").reindex(a.obs_names)
for c in ("n_fragments", "TSS_enrichment"):
    a.obs[c] = qc[c].fillna(0).values
a.obs["pass_qc"] = qc["pass_qc"].fillna(False).astype(bool).values
shutil.rmtree(store)
a.write_zarr(store)
"""


def run(rows, analysis, step, rep, threads, cmd):
    """Run one CLI step under /usr/bin/time and append a result row."""
    with tempfile.NamedTemporaryFile("r", suffix=".time") as t:
        full = ["/usr/bin/time", "-f", "%e %U %S %M", "-o", t.name, *map(str, cmd)]
        r = subprocess.run(full, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, check=False)
        if r.returncode:
            raise SystemExit(f"{analysis}/{step} failed:\n{r.stderr[-2000:]}")
        wall, usr, sys_, kb = t.read().split()[-4:]
    rows.append({"analysis": analysis, "step": step, "repeat": rep, "wall_s": float(wall),
                 "cpu_s": round(float(usr) + float(sys_), 2), "peak_rss_mb": round(int(kb) / 1024, 1),
                 "n_threads": threads})
    print(f"[{rep}] {analysis:9s} {step:14s} {float(wall):8.1f}s  {int(kb) / 1048576:5.2f} GB", flush=True)


def read(path):
    return ad.read_zarr(zarr.open_group(str(path), mode="r", use_consolidated=False))


def ami_macro_f1(lab, az):
    """AMI and macro-F1 vs Azimuth broad labels; `lab` and `az` are aligned, with `az` already non-NaN.
    Each cluster takes its majority Azimuth class (Unassigned cells excluded); macro-F1 averages the F1 of
    the BROAD_F1 classes with n >= 100 in Azimuth."""
    ami = float(adjusted_mutual_info_score(az, lab))
    keep = az != "Unassigned"
    maj = pd.Series(az[keep]).groupby(lab[keep]).agg(lambda s: s.value_counts().index[0])
    pred = maj.reindex(lab[keep]).to_numpy()
    f1 = [f1_score(az[keep] == c, pred == c, zero_division=0) for c in BROAD_F1 if (az == c).sum() >= 100]
    return ami, float(np.mean(f1))

def metrics(w, azimuth, rep, sfx=""):
    """Clusters, silhouette, ARI, AMI and macro-F1 vs Azimuth per analysis; silhouette on the full embedding, as sc10k does."""
    rna, atac, wnn = read(w / "rna.zarr"), read(w / "atac.zarr"), read(w / "wnn.zarr")
    out = []

    def add(analysis, emb, labels, names, x):
        x = np.asarray(x, dtype=np.float64)
        ok = np.isfinite(x).all(1)
        lab = np.asarray(labels).astype(str)[ok]
        az = azimuth.reindex(names[ok]).values
        have = pd.notna(az)
        ami, mf1 = ami_macro_f1(lab[have], az[have])
        out.append({"repeat": rep, "analysis": analysis, "embedding": emb, "cells": int(ok.sum()), "clusters": len(set(lab)),
                    "silhouette": round(float(silhouette_score(x[ok], lab, random_state=0)), 4),
                    "ari_azimuth": round(float(adjusted_rand_score(az[have], lab[have])), 4),
                    "ami_azimuth": round(ami, 4), "macro_f1_broad": round(mf1, 4)})

    add("rna", "rna_pca", rna.obs["leiden"], rna.obs_names, rna.obsm["X_pca"])
    add("atac" + sfx, "atac_spectral", atac.obs["leiden"], atac.obs_names, atac.obsm["X_spectral"])
    c = wnn.obs_names
    add("multiome" + sfx, "atac_spectral", wnn.obs["wnn_leiden"], c, atac[c].obsm["X_spectral"])
    add("multiome" + sfx, "rna_pca", wnn.obs["wnn_leiden"], c, rna[c].obsm["X_pca"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--repeats", type=int, default=2)
    ap.add_argument("--atac-features", choices=["peaks", "tiles"], default="peaks")
    ap.add_argument("--bin-dir", type=Path, default=BIN, help="directory with the *-rs binaries")
    ap.add_argument("--work", type=Path, default=Path(tempfile.gettempdir()) / "bench")
    ap.add_argument("--out", type=Path, default=Path(__file__).parent)
    ap.add_argument("--wnn-mode", choices=["seurat", "muon"], default="seurat",
                    help="cellWNN kernels: seurat (defaults: L2 + Seurat kernels) or muon (--no-l2-norm --muon, muon parity)")
    a = ap.parse_args()
    t = a.threads
    a.out.mkdir(parents=True, exist_ok=True)
    azimuth = pd.read_csv(AZIMUTH, index_col="barcode")["broad_cell_type"]
    a.work.mkdir(parents=True, exist_ok=True)
    barcodes = a.work / "gex_barcodes.txt"
    with h5py.File(f"{PFX}filtered_feature_bc_matrix.h5", "r") as f:
        barcodes.write_text("".join(b.decode() + "\n" for b in f["matrix/barcodes"][:]))
    rows, mrows = [], []

    for rep in range(1, a.repeats + 1):
        w = a.work / f"rep{rep}"
        shutil.rmtree(w, ignore_errors=True)
        w.mkdir(parents=True)
        b = lambda n: a.bin_dir / f"{n}-rs"

        # RNA
        run(rows, "rna", "cellQC-rna", rep, t, [b("cellQC-rna"), "-i", f"{PFX}filtered_feature_bc_matrix.h5", "-o", w / "rna.qc.zarr"])
        run(rows, "rna", "cellRNA", rep, t, [b("cellRNA"), "-i", w / "rna.qc.zarr", "-o", w / "rna.zarr", "-p", t])
        run(rows, "rna", "cellNeighbors", rep, t, [b("cellNeighbors"), "-i", w / "rna.zarr", "--use-rep", "X_pca", "--n-dims", RNA_PCS, "-k", 15, "-p", t])
        run(rows, "rna", "cellCluster", rep, t, [b("cellCluster"), "-i", w / "rna.zarr", "--seed", 0, "-p", t])

        # ATAC: peaks (default) or tiles; the rest of the chain is shared
        if a.atac_features == "peaks":
            sfx, feat = "", ["--peaks", f"{PFX}atac_peaks.bed"]
        else:
            sfx, feat = "_tiles", ["--bins", 5000]
        run(rows, "atac" + sfx, "cellCountMatrix-atac", rep, t, [b("cellCountMatrix-atac"), "-i", f"{PFX}atac_fragments.tsv.gz", "-o", w / "atac.zarr",
            "--chrom-sizes", REF / "GRCh38.chrom.sizes", *feat, "--barcodes", barcodes, "-p", t])
        run(rows, "atac" + sfx, "cellQC-atac", rep, t, [b("cellQC-atac"), "-f", f"{PFX}atac_fragments.tsv.gz", "-o", w / "qc.tsv",
            "--peaks", f"{PFX}atac_peaks.bed", "--tss", REF / "gencode.v50.primary_assembly.annotation.gtf.gz",
            "--barcodes", barcodes, "-p", t])
        run(rows, "atac" + sfx, "merge_qc", rep, t, [sys.executable, "-c", MERGE_QC, w / "atac.zarr", w / "qc.tsv"])
        run(rows, "atac" + sfx, "cellSpectral-atac", rep, t, [b("cellSpectral-atac"), "-i", w / "atac.zarr", "-p", t])
        run(rows, "atac" + sfx, "cellNeighbors", rep, t, [b("cellNeighbors"), "-i", w / "atac.zarr", "--use-rep", "X_spectral", "-k", 15, "-p", t])
        run(rows, "atac" + sfx, "cellCluster", rep, t, [b("cellCluster"), "-i", w / "atac.zarr", "--seed", 0, "-p", t])

        # Multiome
        wnn_flags = ["--no-l2-norm", "--muon"] if a.wnn_mode == "muon" else []
        run(rows, "multiome" + sfx, "cellWNN", rep, t, [b("cellWNN"), "--input1", w / "rna.zarr", "--input2", w / "atac.zarr",
            "--n-dims1", RNA_PCS, *wnn_flags, "-o", w / "wnn.zarr", "-p", t])
        run(rows, "multiome" + sfx, "cellCluster", rep, t, [b("cellCluster"), "-i", w / "wnn.zarr", "--graph", "wnn_connectivities",
            "--key-added", "wnn_leiden", "--seed", 0, "-p", t])

        mrows += metrics(w, azimuth, rep, sfx)
        print(pd.DataFrame([m for m in mrows if m["repeat"] == rep]).to_string(index=False), flush=True)

    for name, data in (("pipeline_results.tsv", rows), ("pipeline_metrics.tsv", mrows)):
        with open(a.out / name, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t")
            wr.writeheader()
            wr.writerows(data)
    print(f"wrote {a.out / 'pipeline_results.tsv'} and {a.out / 'pipeline_metrics.tsv'}")


if __name__ == "__main__":
    main()
