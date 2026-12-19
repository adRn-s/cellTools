#!/usr/bin/env python
"""Score scDblFinder and DoubletFinder on the Kang samples against the same labels as doublet_kang_pbmc.py.  (doublet_kang_pbmc.md)

    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_kang_external.py WORKDIR [--samples A B C ctrl stim]

Reads WORKDIR/<sample>/external_<tool>.tsv from doublet_kang_external.R and writes doublet_kang_external.tsv with the columns and metrics of
doublet_kang_pbmc.tsv (setting = scdblfinder | doubletfinder); auc and ap are written for both settings (their scores do not depend on a rule).
"""
import argparse
import csv
from pathlib import Path

import doublet_gaps_common as c
import doublet_kang_pbmc as k
import numpy as np

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--samples", nargs="+", default=list(k.SAMPLES), choices=list(k.SAMPLES))
    a = ap.parse_args()
    rows = []
    for sample in a.samples:
        labels = k.read_kang_labels(*k.SAMPLES[sample][3:])
        for tool in ("scdblfinder", "doubletfinder"):
            table = c.read_tsv(a.workdir / sample / f"external_{tool}.tsv")
            for seed in sorted({int(r["seed"]) for r in table}):
                sub = [r for r in table if int(r["seed"]) == seed and r["barcode"] in labels]
                y = np.array([labels[r["barcode"]][0] for r in sub])
                s = np.array([float(r["score"]) for r in sub])
                pred = np.array([r["call"] == "TRUE" for r in sub])
                p, rec, f1 = c.prf(pred, y)
                ds = f"kang_{sample}"
                rows += [(ds, tool, seed, v, m) for m, v in
                         (("called", int(pred.sum())), ("precision", p), ("recall", rec), ("f1", f1), ("dbl_frac", float(y.mean())),
                          ("n_cells", len(y)), ("auc", c.auc(s, y)), ("ap", c.ap(s, y)))]
                for t in sorted({labels[r["barcode"]][1] for r in sub}):
                    m = np.array([labels[r["barcode"]][1] == t for r in sub]) & (y == 1)
                    if m.sum() >= 20:
                        rows.append((ds, tool, seed, float(pred[m].mean()), f"recall:{t}"))
    with open(HERE / "doublet_kang_external.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "setting", "seed", "value", "metric"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
