#!/usr/bin/env python
"""cellDoublet-rna on the Kang 2018 PBMC lanes, `--threshold auto` against `--threshold estimate`.  (doublet_kang_pbmc.md)

    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_kang_pbmc.py WORKDIR --bin-dir DIR [--samples A B C ctrl stim] [--seeds 0 1 2] [-p 4]

Data: GSE96583 (data/kang2018_pbmc): batch 1 = lanes A, B, C (8 donors, 3 pools); batch 2 = ctrl and IFN-beta stimulated PBMC (8 donors).
Labels: demuxlet `multiplets` (singlet = 0, doublet = 1, ambs dropped) and the authors' cell types (`cell` / `cell.type`).
Per sample: cellQC-rna + cellRNA from the mtx, then cellDoublet-rna once per seed and threshold rule.
Writes doublet_kang_pbmc.tsv (dataset = sample, setting = auto|estimate, seed, value, metric): called, precision, recall, f1, dbl_frac, n_cells,
and `recall:<cell type>` (share of labelled doublets called, grouped by the cell type of the label); auc and ap under `auto` only.
"""
import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path

import doublet_gaps_common as c

HERE = Path(__file__).resolve().parent
RULES = {"auto": ["--threshold", "auto"], "estimate": ["--threshold", "estimate"]}
# sample -> (GSM prefix, matrix file, genes file, label file, filter column on the label row, filter value)
RAW = c.DATA / "kang2018_pbmc"
SAMPLES = {
    "A": ("GSM2560245", "GSM2560245_A.mat.gz", "GSE96583_batch1.genes.tsv.gz", "batch1", "A"),
    "B": ("GSM2560246", "GSM2560246_B.mat.gz", "GSE96583_batch1.genes.tsv.gz", "batch1", "B"),
    "C": ("GSM2560247", "GSM2560247_C.mat.gz", "GSE96583_batch1.genes.tsv.gz", "batch1", "C"),
    "ctrl": ("GSM2560248", "GSM2560248_2.1.mtx.gz", "GSE96583_batch2.genes.tsv.gz", "batch2", "ctrl"),
    "stim": ("GSM2560249", "GSM2560249_2.2.mtx.gz", "GSE96583_batch2.genes.tsv.gz", "batch2", "stim"),
}


def read_kang_labels(batch, sample):
    """barcode -> (0|1, cell type) for singlets and doublets of one sample; the first header name is the second column of the file."""
    with gzip.open(RAW / f"GSE96583_{batch}.total.tsne.df.tsv.gz", "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        col = {n: i + 1 for i, n in enumerate(head)}
        key = col["batch"] if batch == "batch1" else col["stim"]
        mult = col["multiplets"]
        ctype = col["cell.type"] if batch == "batch1" else col["cell"]
        out = {}
        for line in f:
            r = line.rstrip("\n").split("\t")
            if r[key] == sample and r[mult] in ("singlet", "doublet"):
                out[r[0]] = (int(r[mult] == "doublet"), r[ctype])
    return out


def prep_sample(sample, work, bin_dir, threads):
    gsm, mtx, genes, _, _ = SAMPLES[sample]
    d = work / sample
    d.mkdir(parents=True, exist_ok=True)
    for name, src in (("matrix.mtx.gz", RAW / "raw" / mtx), ("barcodes.tsv.gz", RAW / "raw" / f"{gsm}_barcodes.tsv.gz"),
                      ("features.tsv.gz", RAW / genes)):
        if not (d / name).exists():
            (d / name).symlink_to(src)
    qc, rna = d / "rna_qc.zarr", d / "rna.zarr"
    if not qc.exists():
        c.run([bin_dir / "cellQC-rna-rs", "-i", d, "-o", qc], d / "qc.log")
    if not rna.exists():
        c.run([bin_dir / "cellRNA-rs", "-i", qc, "-o", rna, "-p", threads], d / "rna.log")
    return d, rna


def score_rows(ds, setting, seed, scores_tsv, labels, with_ranking):
    lab = {b: v[0] for b, v in labels.items()}
    bcs, s, pred, y = c.scored_vs_labels(scores_tsv, lab)
    p, r, f1 = c.prf(pred, y)
    out = [(ds, setting, seed, v, m) for m, v in
           (("called", int(pred.sum())), ("precision", p), ("recall", r), ("f1", f1), ("dbl_frac", float(y.mean())), ("n_cells", len(y)))]
    by = defaultdict(lambda: [0, 0])
    for b, pr, yy in zip(bcs, pred, y):
        if yy:
            by[labels[b][1]][0] += int(pr)
            by[labels[b][1]][1] += 1
    out += [(ds, setting, seed, hit / n, f"recall:{t}") for t, (hit, n) in sorted(by.items()) if n >= 20]
    if with_ranking:
        out += [(ds, setting, seed, c.auc(s, y), "auc"), (ds, setting, seed, c.ap(s, y), "ap")]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--bin-dir", type=Path, required=True)
    ap.add_argument("--samples", nargs="+", default=list(SAMPLES), choices=list(SAMPLES))
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("-p", "--threads", type=int, default=4)
    a = ap.parse_args()
    B, rows = a.bin_dir, []
    for sample in a.samples:
        d, rna = prep_sample(sample, a.workdir, B, a.threads)
        labels = read_kang_labels(*SAMPLES[sample][3:])
        for seed in a.seeds:
            for rule, flags in RULES.items():
                o = d / f"runs_s{seed}_{rule}"
                o.mkdir(exist_ok=True)
                if not (o / "rna.doublet_scores.tsv").exists():
                    c.run([B / "cellDoublet-rna-rs", "-i", rna, "-o", o / "rna.zarr", "--seed", seed, "-p", a.threads, *flags], o / "rna.log")
                rows += score_rows(f"kang_{sample}", rule, seed, o / "rna.doublet_scores.tsv", labels, rule == "auto")
        print(f"{sample} done", flush=True)
    with open(HERE / "doublet_kang_pbmc.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "setting", "seed", "value", "metric"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
