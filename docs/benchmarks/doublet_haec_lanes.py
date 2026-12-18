#!/usr/bin/env python
"""cellDoublet-rna / -atac / -multiome on all seven HAEC multiome lanes, `--threshold auto` against `--threshold estimate`.  (doublet_haec_lanes.md)

    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_haec_lanes.py WORKDIR --bin-dir DIR [--lanes 1 2 ...] [--seeds 0 1 2] [-p 4]

Per lane: cellQC-rna + cellRNA from the filtered .h5, 5 kb tiles from the fragments (cells = filtered barcodes), GRCh38 chrom sizes.
Each tool runs once per seed and threshold rule; demuxlet SNG/DBL calls (AMB dropped) only score the output.
Writes doublet_haec_lanes.tsv (dataset = laneN_{rna,atac,multiome}, setting = auto|estimate, seed, value, metric). `auc` and `ap` do not
depend on the threshold and are written under `auto` only; the multiome rows use the `any` mode of the two tools run with the same rule.
"""
import argparse
import csv
from pathlib import Path

import doublet_gaps_common as c
import numpy as np

HERE = Path(__file__).resolve().parent
RULES = {"auto": ["--threshold", "auto"], "estimate": ["--threshold", "estimate"]}


def score_rows(ds, setting, seed, scores_tsv, labels, with_ranking):
    _, s, pred, y = c.scored_vs_labels(scores_tsv, labels)
    p, r, f1 = c.prf(pred, y)
    out = [(ds, setting, seed, v, m) for m, v in
           (("called", int(pred.sum())), ("precision", p), ("recall", r), ("f1", f1), ("dbl_frac", float(y.mean())), ("n_cells", len(y)))]
    if with_ranking:
        out += [(ds, setting, seed, c.auc(s, y), "auc"), (ds, setting, seed, c.ap(s, y), "ap")]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--bin-dir", type=Path, required=True)
    ap.add_argument("--lanes", type=int, nargs="+", default=list(c.LANES))
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("-p", "--threads", type=int, default=4)
    a = ap.parse_args()
    B, rows = a.bin_dir, []
    for lane in a.lanes:
        st = c.prep_lane(lane, a.workdir, B, a.threads)
        labels = c.read_labels(st["best"])
        for seed in a.seeds:
            for rule, flags in RULES.items():
                o = st["dir"] / f"runs_s{seed}_{rule}"
                o.mkdir(exist_ok=True)
                common = ["--seed", seed, "-p", a.threads, *flags]
                if not (o / "rna.doublet_scores.tsv").exists():
                    c.run([B / "cellDoublet-rna-rs", "-i", st["rna"], "-o", o / "rna.zarr", *common], o / "rna.log")
                if not (o / "atac.doublet_scores.tsv").exists():
                    c.run([B / "cellDoublet-atac-rs", "-i", st["atac"], "-o", o / "atac.zarr", *common], o / "atac.log")
                if not (o / "multiome.tsv").exists():
                    c.run([B / "cellDoublet-multiome-rs", "--rna-scores", o / "rna.doublet_scores.tsv", "--atac-scores",
                           o / "atac.doublet_scores.tsv", "-o", o / "multiome.tsv", "--mode", "any"], o / "multiome.log")
                for mod in ("rna", "atac"):
                    rows += score_rows(f"lane{lane}_{mod}", rule, seed, o / f"{mod}.doublet_scores.tsv", labels, rule == "auto")
                rows += multiome_rows(f"lane{lane}_multiome", rule, seed, o / "multiome.tsv", labels)
        print(f"lane {lane} done", flush=True)
    with open(HERE / "doublet_haec_lanes.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "setting", "seed", "value", "metric"])
        w.writerows(rows)


def multiome_rows(ds, setting, seed, tsv, labels):
    rows = [r for r in c.read_tsv(tsv) if r["barcode"] in labels]
    y = np.array([labels[r["barcode"]] for r in rows])
    pred = np.array([r["predicted_doublet"] == "true" for r in rows])
    # combined_rank is a rank in [0, 1]; higher = more doublet-like
    s = np.array([float(r["combined_rank"]) for r in rows])
    p, r_, f1 = c.prf(pred, y)
    out = [(ds, setting, seed, v, m) for m, v in
           (("called", int(pred.sum())), ("precision", p), ("recall", r_), ("f1", f1), ("dbl_frac", float(y.mean())), ("n_cells", len(y)))]
    if setting == "auto":
        out += [(ds, setting, seed, c.auc(s, y), "auc"), (ds, setting, seed, c.ap(s, y), "ap")]
    return out


if __name__ == "__main__":
    main()
