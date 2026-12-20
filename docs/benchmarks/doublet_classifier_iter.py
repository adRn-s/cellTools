#!/usr/bin/env python
"""`cellDoublet-rna --score classifier` with 0, 1 and 2 scDblFinder-style refits (`--classifier-iter N`).  (doublet_classifier_iter.md)

    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_classifier_iter.py WORKDIR --bin-dir DIR
        [--kang A B C ctrl stim] [--mixes GM12878_3T3 K562_Raw] [--seeds 0 1 2] [-p 4]

Settings: knn (context), classifier, classifier_iter1, classifier_iter2; all `--threshold auto` (expected-rate cut for the classifier), one binary.
Kang 2018 PBMC (demuxlet labels) as in doublet_kang_pbmc.py; SHARE-seq species mixes as in doublet_shareseq_clf.py (truth = human UMI fraction band).
Writes doublet_classifier_iter.tsv (dataset, setting, seed, value, metric).
"""
import argparse
import csv
from pathlib import Path

import doublet_gaps_common as c
import doublet_kang_pbmc as k
import doublet_shareseq_clf as s

HERE = Path(__file__).resolve().parent
CLF = ["--score", "classifier"]
SETTINGS = {"knn": [], "classifier": CLF, "classifier_iter1": [*CLF, "--classifier-iter", "1"], "classifier_iter2": [*CLF, "--classifier-iter", "2"]}
KEEP = ("auc", "ap", "called", "precision", "recall", "f1", "n_pos", "n_cells")


def score(rna, d, seed, setting, bin_dir, threads):
    o = d / f"iter_s{seed}_{setting}"
    o.mkdir(exist_ok=True)
    if not (o / "rna.doublet_scores.tsv").exists():
        c.run([bin_dir / "cellDoublet-rna-rs", "-i", rna, "-o", o / "rna.zarr", "--seed", seed, "-p", threads,
               "--threshold", "auto", *SETTINGS[setting]], o / "rna.log")
    return o / "rna.doublet_scores.tsv"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--bin-dir", type=Path, required=True)
    ap.add_argument("--kang", nargs="*", default=list(k.SAMPLES), choices=list(k.SAMPLES))
    ap.add_argument("--mixes", nargs="*", default=list(s.MIX), choices=list(s.MIX))
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("-p", "--threads", type=int, default=4)
    a = ap.parse_args()
    rows = []
    for sample in a.kang:
        d, rna = k.prep_sample(sample, a.workdir, a.bin_dir, a.threads)
        labels = k.read_kang_labels(*k.SAMPLES[sample][3:])
        for seed in a.seeds:
            for setting in SETTINGS:
                p = score(rna, d, seed, setting, a.bin_dir, a.threads)
                rows += [r for r in k.score_rows(f"kang_{sample}", setting, seed, p, labels, True) if r[4] in KEEP]
        print(f"kang {sample} done", flush=True)
    for ds in a.mixes:
        mtx, labels, celltype, info = s.prep_mix(ds, a.workdir)
        print(ds, info, flush=True)
        d = a.workdir / ds
        qc, rna = d / "qc.zarr", d / "rna.zarr"
        if not qc.exists():
            c.run([a.bin_dir / "cellQC-rna-rs", "-i", mtx, "-o", qc], d / "qc.log")
        if not rna.exists():
            c.run([a.bin_dir / "cellRNA-rs", "-i", qc, "-o", rna, "-p", a.threads], d / "rna.log")
        for seed in a.seeds:
            for setting in SETTINGS:
                p = score(rna, d, seed, setting, a.bin_dir, a.threads)
                rows += [r for r in s.score_rows(ds, setting, seed, p, labels, celltype) if r[4] in KEEP]
        print(f"{ds} done", flush=True)
    with open(HERE / "doublet_classifier_iter.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "setting", "seed", "value", "metric"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
