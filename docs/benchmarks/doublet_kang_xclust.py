#!/usr/bin/env python
"""cellDoublet-rna `--sim-mode random` (baseline) against `--sim-mode cross-cluster` on the Kang 2018 PBMC lanes, `--threshold auto`.  (doublet_kang_xclust.md)

    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_kang_xclust.py WORKDIR --bin-dir DIR [--samples A B C ctrl stim] [--seeds 0 1 2] [-p 4]

Data, labels and the per-sample QC/RNA stores are those of doublet_kang_pbmc.py (imported, not copied).
Writes doublet_kang_xclust.tsv (dataset = sample, setting = random|cross-cluster, seed, value, metric): auc, ap, called, precision, recall, f1.
"""
import argparse
import csv
from pathlib import Path

import doublet_gaps_common as c
import doublet_kang_pbmc as k

HERE = Path(__file__).resolve().parent
SETTINGS = {"random": [], "cross-cluster": ["--sim-mode", "cross-cluster"]}
METRICS = ("auc", "ap", "called", "precision", "recall", "f1")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--bin-dir", type=Path, required=True)
    ap.add_argument("--samples", nargs="+", default=list(k.SAMPLES), choices=list(k.SAMPLES))
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("-p", "--threads", type=int, default=4)
    a = ap.parse_args()
    B, rows = a.bin_dir, []
    for sample in a.samples:
        d, rna = k.prep_sample(sample, a.workdir, B, a.threads)
        labels = k.read_kang_labels(*k.SAMPLES[sample][3:])
        for seed in a.seeds:
            for setting, flags in SETTINGS.items():
                o = d / f"xc_s{seed}_{setting}"
                o.mkdir(exist_ok=True)
                if not (o / "rna.doublet_scores.tsv").exists():
                    c.run([B / "cellDoublet-rna-rs", "-i", rna, "-o", o / "rna.zarr", "--seed", seed, "-p", a.threads,
                           "--threshold", "auto", *flags], o / "rna.log")
                rows += [r for r in k.score_rows(f"kang_{sample}", setting, seed, o / "rna.doublet_scores.tsv", labels, True)
                         if r[4] in METRICS]
        print(f"{sample} done", flush=True)
    with open(HERE / "doublet_kang_xclust.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "setting", "seed", "value", "metric"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
