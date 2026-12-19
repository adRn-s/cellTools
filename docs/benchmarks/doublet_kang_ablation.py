#!/usr/bin/env python
"""scDblFinder component ablation on Kang 2018 PBMC (doublet_kang_ablation.md).

    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_kang_ablation.py prep WORKDIR --bin-dir BIN   # QC + cellRNA + one cellDoublet run (cell list)
    (conda env scdblfinder44) Rscript docs/benchmarks/doublet_kang_ablation.R WORKDIR/<sample>                   # per sample
    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_kang_ablation.py score WORKDIR               # writes doublet_kang_ablation.tsv

Columns and metrics as doublet_kang_pbmc.tsv; setting = the scDblFinder variant of doublet_kang_ablation.R.
"""
import argparse
import csv
from pathlib import Path

import doublet_gaps_common as c
import doublet_kang_pbmc as k
import numpy as np

HERE = Path(__file__).resolve().parent


def prep(a):
    for sample in a.samples:
        d, rna = k.prep_sample(sample, a.workdir, a.bin_dir, a.threads)
        o = d / "runs_s0_auto"
        o.mkdir(exist_ok=True)
        if not (o / "rna.doublet_scores.tsv").exists():
            c.run([a.bin_dir / "cellDoublet-rna-rs", "-i", rna, "-o", o / "rna.zarr", "--seed", 0, "-p", a.threads, "--threshold", "auto"], o / "rna.log")


def score(a):
    rows = []
    for sample in a.samples:
        labels = k.read_kang_labels(*k.SAMPLES[sample][3:])
        table = [r for f in sorted((a.workdir / sample).glob("ablation*.tsv")) for r in c.read_tsv(f)]
        for v in sorted({r["variant"] for r in table}):
            for seed in sorted({int(r["seed"]) for r in table}):
                sub = [r for r in table if r["variant"] == v and int(r["seed"]) == seed and r["barcode"] in labels]
                y = np.array([labels[r["barcode"]][0] for r in sub])
                s = np.array([float(r["score"]) for r in sub])
                pred = np.array([r["call"] == "TRUE" for r in sub])
                p, rec, f1 = c.prf(pred, y)
                rows += [(f"kang_{sample}", v, seed, val, m) for m, val in
                         (("called", int(pred.sum())), ("precision", p), ("recall", rec), ("f1", f1), ("dbl_frac", float(y.mean())),
                          ("n_cells", len(y)), ("auc", c.auc(s, y)), ("ap", c.ap(s, y)))]
    with open(HERE / "doublet_kang_ablation.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "setting", "seed", "value", "metric"])
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["prep", "score"])
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--bin-dir", type=Path)
    ap.add_argument("--samples", nargs="+", default=list(k.SAMPLES), choices=list(k.SAMPLES))
    ap.add_argument("-p", "--threads", type=int, default=4)
    a = ap.parse_args()
    prep(a) if a.mode == "prep" else score(a)


if __name__ == "__main__":
    main()
