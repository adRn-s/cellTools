#!/usr/bin/env python
"""`cellDoublet-rna --score classifier --threshold auto`: valley rule (old binary) against expected-rate rule (new binary).  (doublet_threshold_clf.md)

    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_threshold_clf.py WORKDIR --bin-dir NEW_DIR --old-bin OLD_cellDoublet-rna-rs
        [--samples A B C ctrl stim] [--seeds 0 1 2] [-p 4]

Settings (dataset = kang_<sample>, setting, seed, value, metric): knn and classifier_valley run the old binary, classifier_expected the new one.
Data, labels and per-sample QC/RNA stores are those of doublet_kang_pbmc.py. Directories `clf_s<seed>_knn` and `clf_s<seed>_classifier` of
doublet_kang_clf.py are reused when present (old binary, same code).
Also reports called counts on SHARE-seq brain (no truth) when --brain is given.
"""
import argparse
import csv
from pathlib import Path

import doublet_gaps_common as c
import doublet_kang_pbmc as k
import doublet_shareseq_clf as s

HERE = Path(__file__).resolve().parent
CLF = ["--score", "classifier"]
# setting -> (uses new binary, flags, directory name)
SETTINGS = {
    "knn": (False, [], "knn"),
    "classifier_valley": (False, CLF, "classifier"),
    "classifier_expected": (True, CLF, "classifier_expected"),
}
METRICS = ("auc", "ap", "called", "precision", "recall", "f1")


def run_setting(rna, d, seed, setting, new_bin, old_bin, threads):
    use_new, flags, name = SETTINGS[setting]
    o = d / f"clf_s{seed}_{name}"
    o.mkdir(exist_ok=True)
    if not (o / "rna.doublet_scores.tsv").exists():
        exe = new_bin / "cellDoublet-rna-rs" if use_new else old_bin
        c.run([exe, "-i", rna, "-o", o / "rna.zarr", "--seed", seed, "-p", threads, "--threshold", "auto", *flags], o / "rna.log")
    return o / "rna.doublet_scores.tsv"


def called(path):
    return sum(r["predicted_doublet"] == "true" for r in c.read_tsv(path))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--bin-dir", type=Path, required=True)
    ap.add_argument("--old-bin", type=Path, required=True)
    ap.add_argument("--samples", nargs="+", default=list(k.SAMPLES), choices=list(k.SAMPLES))
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("--brain", type=Path, help="SHARE-seq work dir (use doublet_shareseq_clf.py's brain store) to report called counts")
    ap.add_argument("-p", "--threads", type=int, default=4)
    a = ap.parse_args()
    rows = []
    for sample in a.samples:
        d, rna = k.prep_sample(sample, a.workdir, a.bin_dir, a.threads)
        labels = k.read_kang_labels(*k.SAMPLES[sample][3:])
        for seed in a.seeds:
            for setting in SETTINGS:
                p = run_setting(rna, d, seed, setting, a.bin_dir, a.old_bin, a.threads)
                rows += [r for r in k.score_rows(f"kang_{sample}", setting, seed, p, labels, True) if r[4] in METRICS]
        print(f"{sample} done", flush=True)
    if a.brain:
        d = a.brain / "brain"
        mtx = s.prep_single("brain", a.brain, 0)[0]
        qc, rna = d / "qc.zarr", d / "rna.zarr"
        if not qc.exists():
            c.run([a.bin_dir / "cellQC-rna-rs", "-i", mtx, "-o", qc], d / "qc.log")
        if not rna.exists():
            c.run([a.bin_dir / "cellRNA-rs", "-i", qc, "-o", rna, "-p", a.threads], d / "rna.log")
        for seed in a.seeds:
            for setting in SETTINGS:
                p = run_setting(rna, d, seed, setting, a.bin_dir, a.old_bin, a.threads)
                rows.append(("shareseq_brain", setting, seed, called(p), "called"))
        print("brain done", flush=True)
    with open(HERE / "doublet_threshold_clf.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "setting", "seed", "value", "metric"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
