#!/usr/bin/env python
"""cellDoublet-rna `--score knn` against `--score classifier` on the seven HAEC multiome lanes (doublet_haec_clf.md).

    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_haec_clf.py WORKDIR --bin-dir DIR [--lanes 1 2 ...] [--seeds 0 1 2] [-p 4]

Per lane: cellQC-rna + cellRNA from the filtered .h5 (no ATAC). Demuxlet SNG/DBL calls (AMB dropped) only score the output.
Writes doublet_haec_clf.tsv (dataset = laneN, setting = knn|classifier, seed, value, metric), `--threshold auto`.
"""
import argparse
import csv
from pathlib import Path

import doublet_gaps_common as c
from doublet_haec_lanes import score_rows

HERE = Path(__file__).resolve().parent
SETTINGS = {"knn": [], "classifier": ["--score", "classifier"]}


def prep(lane, work, bin_dir, threads):
    w = Path(work) / f"lane{lane}"
    w.mkdir(parents=True, exist_ok=True)
    f = c.lane_files(lane)
    qc, rna = w / "rna_qc.zarr", w / "rna.zarr"
    if not qc.exists():
        c.run([bin_dir / "cellQC-rna-rs", "-i", f["h5"], "-o", qc], w / "rna_qc.log")
    if not rna.exists():
        c.run([bin_dir / "cellRNA-rs", "-i", qc, "-o", rna, "-p", threads], w / "rna.log")
    return w, rna, f["best"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--bin-dir", type=Path, required=True)
    ap.add_argument("--lanes", type=int, nargs="+", default=list(c.LANES))
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("-p", "--threads", type=int, default=4)
    a = ap.parse_args()
    rows = []
    for lane in a.lanes:
        w, rna, best = prep(lane, a.workdir, a.bin_dir, a.threads)
        labels = c.read_labels(best)
        for seed in a.seeds:
            for setting, flags in SETTINGS.items():
                o = w / f"clf_s{seed}_{setting}"
                o.mkdir(exist_ok=True)
                if not (o / "rna.doublet_scores.tsv").exists():
                    c.run([a.bin_dir / "cellDoublet-rna-rs", "-i", rna, "-o", o / "rna.zarr", "--seed", seed, "-p", a.threads,
                           "--threshold", "auto", *flags], o / "rna.log")
                rows += score_rows(f"lane{lane}", setting, seed, o / "rna.doublet_scores.tsv", labels, True)
        print(f"lane {lane} done", flush=True)
    with open(HERE / "doublet_haec_clf.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "setting", "seed", "value", "metric"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
