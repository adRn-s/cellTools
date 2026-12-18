"""Shared helpers of doublet_haec_lanes.py and doublet_amulet_depth.py: demuxlet labels, AUC/AP/F1 (numpy only), tool runs, lane stores."""
import csv
import gzip
import os
import subprocess
from pathlib import Path

import numpy as np

DATA = Path(os.environ.get("CELLTOOLS_DATA", Path(__file__).resolve().parents[2] / "data")).resolve()
HAEC = DATA / "haec_multiome"
ARCHR = DATA / "archr_celllines"
DV = DATA / "doublet_validation"
LANES = range(1, 8)


def run(cmd, log=None):
    """Run a command; the full command line and stderr go to `log` (a Path) when given."""
    cmd = [str(c) for c in cmd]
    r = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if log is not None:
        Path(log).write_text(" ".join(cmd) + "\n" + r.stdout + r.stderr)
    if r.returncode:
        raise RuntimeError(f"{cmd[0]} exit {r.returncode}: {r.stderr[-500:]}")


def read_labels(best_gz):
    """demuxlet .best(.txt).gz -> {barcode: 1 for DBL, 0 for SNG}; AMB and the '.' row are dropped."""
    out = {}
    with gzip.open(best_gz, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        b, best = header.index("BARCODE"), header.index("BEST")
        for line in f:
            p = line.rstrip("\n").split("\t")
            kind = p[best][:3]
            if kind in ("SNG", "DBL"):
                out[p[b]] = int(kind == "DBL")
    return out


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _ranks(x):
    """Average ranks (1-based) with ties."""
    order = np.argsort(x, kind="mergesort")
    r = np.empty(len(x))
    xs = x[order]
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and xs[j + 1] == xs[i]:
            j += 1
        r[order[i : j + 1]] = (i + j) / 2 + 1
        i = j + 1
    return r


def auc(score, y):
    score, y = np.asarray(score, float), np.asarray(y, int)
    n1, n0 = y.sum(), (1 - y).sum()
    if n1 == 0 or n0 == 0:
        return float("nan")
    return float((_ranks(score)[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def ap(score, y):
    score, y = np.asarray(score, float), np.asarray(y, int)
    if y.sum() == 0:
        return float("nan")
    o = np.argsort(-score, kind="mergesort")
    tp = np.cumsum(y[o])
    prec = tp / np.arange(1, len(y) + 1)
    return float((prec * y[o]).sum() / y.sum())


def prf(pred, y):
    pred, y = np.asarray(pred, bool), np.asarray(y, bool)
    tp = int((pred & y).sum())
    p = tp / pred.sum() if pred.sum() else float("nan")
    r = tp / y.sum() if y.sum() else float("nan")
    f1 = 2 * p * r / (p + r) if tp else 0.0
    return p, r, f1


def scored_vs_labels(scores_tsv, labels, score_col="doublet_score", pred_col="predicted_doublet"):
    """Join a <stem>.doublet_scores.tsv with labels -> (barcodes, score, pred, y) over labelled scored cells."""
    rows = [r for r in read_tsv(scores_tsv) if r["barcode"] in labels]
    return (
        [r["barcode"] for r in rows],
        np.array([float(r[score_col]) for r in rows]),
        np.array([r[pred_col] == "true" for r in rows]),
        np.array([labels[r["barcode"]] for r in rows]),
    )


def lane_files(lane):
    d = HAEC / f"lane{lane}"
    one = lambda pat: next(iter(sorted(d.glob(pat))))  # noqa: E731
    return {
        "barcodes": one("*_barcodes.tsv.gz"),
        "h5": one("*_filtered_feature_bc_matrix.h5"),
        "best": one("*demuxlet*best.gz"),
        "frags": one("*_atac_fragments.tsv.gz"),
    }


def prep_lane(lane, work, bin_dir, threads=4, rna_stores=True):
    """Cache per lane under work/laneN: cells.txt (filtered barcodes), rna_qc.zarr (cellQC-rna from the .h5), rna.zarr (cellRNA), atac5kb.zarr (5 kb tiles).
    Returns the lane's paths."""
    w = Path(work) / f"lane{lane}"
    w.mkdir(parents=True, exist_ok=True)
    f = lane_files(lane)
    cells = w / "cells.txt"
    if not cells.exists():
        with gzip.open(f["barcodes"], "rt") as src:
            cells.write_text("".join(line.split("\t")[0].strip() + "\n" for line in src))
    rna = w / "rna_qc.zarr"
    if rna_stores and not rna.exists():
        run([bin_dir / "cellQC-rna-rs", "-i", f["h5"], "-o", rna], w / "rna_qc.log")
    rnap = w / "rna.zarr"
    if rna_stores and not rnap.exists():
        run([bin_dir / "cellRNA-rs", "-i", rna, "-o", rnap, "-p", threads], w / "rna.log")
    atac = w / "atac5kb.zarr"
    if not atac.exists():
        run(
            [bin_dir / "cellCountMatrix-atac-rs", "-i", f["frags"], "-o", atac, "--chrom-sizes", DV / "haec" / "hg38.chrom.sizes",
             "--barcodes", cells, "--bins", 5000, "-p", threads],
            w / "atac_counts.log",
        )
    return {"dir": w, "cells": cells, "rna": rnap, "atac": atac, "best": f["best"], "frags": f["frags"]}
