#!/usr/bin/env python
"""cellTools brain10k clusters against the three sibling analyses: sc10k (scanpy/muon), r10k (Seurat/Signac), vi10k (Scanpy/muon/scVI).

Reads the cluster labels of one bench_pipeline.py repeat (rna.zarr `leiden`, atac.zarr `leiden`, wnn.zarr `wnn_leiden`, k=15,
resolution 1) and the Leiden/Louvain labels each reference stores for k=15, resolution 1. ARI on the cells both have, plus the
reference-vs-reference ARI as the yardstick (how far the references are from each other, same cells).

    python docs/benchmarks/ref10k_compare.py WORKDIR/rep1 [--out docs/benchmarks/ref10k_compare.tsv]

Output (long): modality, a, b, cells, ari. Cell counts differ by modality because each analysis has its own QC.
"""
import argparse
from itertools import combinations
from pathlib import Path

import anndata as ad
import pandas as pd
import zarr
from sklearn.metrics import adjusted_rand_score

BIO = Path(__file__).resolve().parents[3]
MODS = {"rna": ("rna.zarr", "leiden"), "atac": ("atac.zarr", "leiden"), "wnn": ("wnn.zarr", "wnn_leiden")}


def ours(rep, mod):
    f, col = MODS[mod]
    a = ad.read_zarr(zarr.open_group(str(rep / f), mode="r", use_consolidated=False))
    s = a.obs[col].astype(str)
    return s[s != "-1"]


def refs(mod):
    col = f"{mod}_leiden_r1_k15"
    out = {}
    for name, path in (("sc10k", BIO / "sc10k/results/A/clusters.tsv.gz"), ("r10k", BIO / "r10k/results/clusters.tsv.gz"),
                       ("vi10k", BIO / "vi10k/results/" f"{mod}_clusters.tsv")):
        df = pd.read_csv(path, sep="\t", index_col=0)
        if col in df:
            out[name] = df[col].dropna().astype(str)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rep", type=Path, help="one bench_pipeline.py repeat dir (holds rna/atac/wnn.zarr)")
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "ref10k_compare.tsv")
    a = ap.parse_args()
    rows = []
    for mod in MODS:
        labels = {"cellTools": ours(a.rep, mod), **refs(mod)}
        for x, y in combinations(labels, 2):
            cells = labels[x].index.intersection(labels[y].index)
            rows.append({"modality": mod, "a": x, "b": y, "cells": len(cells),
                         "ari": round(float(adjusted_rand_score(labels[x][cells], labels[y][cells])), 4)})
    df = pd.DataFrame(rows)
    df.to_csv(a.out, sep="\t", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
