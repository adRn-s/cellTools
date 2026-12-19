#!/usr/bin/env python
"""cellDoublet-rna `--score knn` (baseline) against `--score classifier` on SHARE-seq RNA, `--threshold auto`.  (doublet_shareseq_clf.md)

    CELLTOOLS_DATA=<master data dir> python docs/benchmarks/doublet_shareseq_clf.py WORKDIR --bin-dir DIR [--samples ...] [--seeds 0 1 2] [-p 4] [--skin-cells N]

Samples (GSE140203 RNA counts, read in place from data/shareseq/raw):
  GM12878_3T3, K562_Raw264.7: one combined matrix per species mix (hg_ genes from the hg19 file, mm_ genes from the mm10 file, barcodes = union).
    Label: doublet (1) if the human UMI fraction of a barcode with >= 200 UMI total is in BAND, singlet (0) otherwise. Others unlabelled.
  skin, brain: single genome, no truth. Called counts, knn-vs-classifier agreement and called fractions per provided cell type only.

Barcodes are written in the dot form (R1.01.R2.01...) of the `*_celltype.txt.gz` label files; the RNA counts files use commas.
MTX (10x layout, genes x cells) is written once per sample under WORKDIR/<sample>/mtx. --skin-cells N subsamples skin to N cells (seed 0); 0 keeps all.
Writes doublet_shareseq_clf.tsv (dataset, setting, seed, value, metric):
  labelled samples, per setting and seed: auc, ap, called (all scored cells), n_cells (labelled and scored), n_pos (labelled positives);
  unlabelled samples: called, n_cells, called_frac:<cell type>, n_cells:<cell type> (skin, brain);
  every sample, setting knn-classifier: spearman (scores over shared cells), topN_overlap (N = knn called count).
"""

import argparse
import csv
import gzip
from pathlib import Path

import doublet_gaps_common as c
import numpy as np

HERE = Path(__file__).resolve().parent
RAW = c.DATA / "shareseq" / "raw"
SETTINGS = {"knn": [], "classifier": ["--score", "classifier"]}
# sample -> (hg19 counts, mm10 counts)
MIX = {
    "GM12878_3T3": (
        "GSM4156604_GM12878.3T3.rna.hg19.counts.txt.gz",
        "GSM4156605_GM12878.3T3.rna.mm10.counts.txt.gz",
    ),
    "K562_Raw264.7": (
        "GSM4156606_K562.Raw.rna.hg19.counts.txt.gz",
        "GSM4156607_K562.Raw.rna.mm10.counts.txt.gz",
    ),
}
# sample -> (counts, cell-type labels)
SINGLE = {
    "skin": ("GSM4156608_skin.late.anagen.rna.counts.txt.gz", "GSM4156597_skin_celltype.txt.gz"),
    "brain": ("GSM4156610_brain.rna.counts.txt.gz", "GSM4156599_brain_celltype.txt.gz"),
}
SAMPLES = [*MIX, *SINGLE]
MIN_UMI = 200
BAND = (0.2, 0.8)
ALT_BAND = (0.2, 0.6)  # sensitivity check on the upper edge (K562 smeared peak sits at 0.7-0.9)


def read_dense(path):
    """Gene x barcode dense table (header: barcodes) -> (genes, barcodes, gene idx, cell idx, count) over nonzero entries."""
    genes, gi, ci, vi = [], [], [], []
    with gzip.open(path, "rt") as f:
        barcodes = [b.replace(",", ".") for b in f.readline().rstrip("\n").split("\t")[1:]]
        for line in f:
            name, rest = line.rstrip("\n").split("\t", 1)
            v = np.fromstring(rest, dtype=np.int64, sep="\t")
            assert v.size == len(barcodes), f"{path}: {name} has {v.size} values"
            nz = np.flatnonzero(v)
            gi.append(np.full(nz.size, len(genes), dtype=np.int64))
            ci.append(nz)
            vi.append(v[nz])
            genes.append(name)
    return genes, barcodes, np.concatenate(gi), np.concatenate(ci), np.concatenate(vi)


def write_mtx(out, features, barcodes, gi, ci, vals):
    """10x-style MTX directory: matrix.mtx.gz (genes x cells), barcodes.tsv.gz, features.tsv.gz."""
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(out / "matrix.mtx.gz", "wt") as f:
        f.write(
            f"%%MatrixMarket matrix coordinate integer general\n{len(features)} {len(barcodes)} {gi.size}\n"
        )
        np.savetxt(f, np.column_stack([gi + 1, ci + 1, vals]), fmt="%d")
    with gzip.open(out / "barcodes.tsv.gz", "wt") as f:
        f.write("".join(b + "\n" for b in barcodes))
    with gzip.open(out / "features.tsv.gz", "wt") as f:
        f.write("".join(f"{g}\t{g}\tGene Expression\n" for g in features))


def subsample(barcodes, cap):
    """Fixed-seed choice of `cap` cells -> (kept barcodes, cell-index remap with -1 for dropped cells)."""
    keep = np.sort(np.random.default_rng(0).choice(len(barcodes), cap, replace=False))
    remap = np.full(len(barcodes), -1, dtype=np.int64)
    remap[keep] = np.arange(cap)
    return [barcodes[i] for i in keep], remap


def prep_mix(name, work):
    """Combined hg_/mm_ MTX for one species mix -> (mtx dir, labels {barcode: 0|1}, info)."""
    hg, mm = MIX[name]
    gh, bh, gi_h, ci_h, v_h = read_dense(RAW / hg)
    gm, bm, gi_m, ci_m, v_m = read_dense(RAW / mm)
    barcodes = sorted(set(bh) | set(bm))
    pos = {b: i for i, b in enumerate(barcodes)}
    ci_h = np.array([pos[b] for b in bh])[ci_h]
    ci_m = np.array([pos[b] for b in bm])[ci_m]
    n = len(barcodes)
    hum = np.bincount(ci_h, weights=v_h, minlength=n)
    mus = np.bincount(ci_m, weights=v_m, minlength=n)
    tot = hum + mus
    lab_idx = np.flatnonzero(tot >= MIN_UMI)
    frac = hum[lab_idx] / tot[lab_idx]
    y = ((frac >= BAND[0]) & (frac <= BAND[1])).astype(int)
    labels = {barcodes[i]: int(v) for i, v in zip(lab_idx, y)}
    alt = int(((frac >= ALT_BAND[0]) & (frac <= ALT_BAND[1])).sum())
    gi = np.concatenate([gi_h, gi_m + len(gh)])
    ci = np.concatenate([ci_h, ci_m])
    vals = np.concatenate([v_h, v_m])
    out = work / name / "mtx"
    write_mtx(out, [f"hg_{g}" for g in gh] + [f"mm_{g}" for g in gm], barcodes, gi, ci, vals)
    info = {
        "barcodes_union": n,
        "n_ge200": len(lab_idx),
        "n_pos": int(y.sum()),
        "n_neg": int(len(y) - y.sum()),
        "n_pos_alt_0.2_0.6": alt,
        "frac_hist_0.1": np.histogram(frac, bins=np.linspace(0, 1, 11))[0].tolist(),
    }
    return out, labels, None, info


def prep_single(name, work, cap):
    """Single-genome MTX, optionally subsampled -> (mtx dir, None, celltype {barcode: type}, info)."""
    counts, ctype = SINGLE[name]
    genes, barcodes, gi, ci, vals = read_dense(RAW / counts)
    with gzip.open(RAW / ctype, "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        rna_col, ct_col = head.index("rna.bc"), head.index("celltype")
        types = {r[rna_col]: r[ct_col] for r in (line.rstrip("\n").split("\t") for line in f)}
    if cap and cap < len(barcodes):
        barcodes, remap = subsample(barcodes, cap)
        k = remap[ci] >= 0
        gi, ci, vals = gi[k], remap[ci[k]], vals[k]
    celltype = {b: types[b] for b in barcodes if b in types}
    out = work / name / "mtx"
    write_mtx(out, genes, barcodes, gi, ci, vals)
    return out, None, celltype, {"n_mtx_cells": len(barcodes), "n_celltype_matched": len(celltype)}


def spearman(x, y):
    return float(np.corrcoef(c._ranks(np.asarray(x, float)), c._ranks(np.asarray(y, float)))[0, 1])


def read_scores(path):
    """doublet_scores.tsv -> {barcode: (score, predicted)}."""
    return {
        r["barcode"]: (float(r["doublet_score"]), r["predicted_doublet"] == "true")
        for r in c.read_tsv(path)
    }


def score_rows(ds, setting, seed, path, labels, celltype):
    scores = read_scores(path)
    n_called = sum(p for _, p in scores.values())
    if labels is not None:
        _, s, _, y = c.scored_vs_labels(path, labels)
        return [
            (ds, setting, seed, c.auc(s, y), "auc"),
            (ds, setting, seed, c.ap(s, y), "ap"),
            (ds, setting, seed, n_called, "called"),
            (ds, setting, seed, len(y), "n_cells"),
            (ds, setting, seed, int(y.sum()), "n_pos"),
        ]
    out = [(ds, setting, seed, n_called, "called"), (ds, setting, seed, len(scores), "n_cells")]
    if celltype:
        by = {}
        for b, (_, p) in scores.items():
            if b in celltype:
                t = by.setdefault(celltype[b], [0, 0])
                t[0] += int(p)
                t[1] += 1
        out += [
            (ds, setting, seed, hit / n, f"called_frac:{t}") for t, (hit, n) in sorted(by.items())
        ]
        out += [(ds, setting, seed, n, f"n_cells:{t}") for t, (_, n) in sorted(by.items())]
    return out


def pair_rows(ds, seed, knn_path, clf_path):
    """Spearman of the two score vectors over shared cells, and overlap of the top-N cells (N = knn called count)."""
    knn, clf = read_scores(knn_path), read_scores(clf_path)
    shared = sorted(set(knn) & set(clf))
    rho = spearman([knn[b][0] for b in shared], [clf[b][0] for b in shared])
    n = sum(knn[b][1] for b in shared)
    top_knn = set(sorted(shared, key=lambda b: -knn[b][0])[:n])
    top_clf = set(sorted(shared, key=lambda b: -clf[b][0])[:n])
    return [
        (ds, "knn-classifier", seed, rho, "spearman"),
        (ds, "knn-classifier", seed, len(top_knn & top_clf) / n, "topN_overlap"),
    ]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--bin-dir", type=Path, required=True)
    ap.add_argument("--samples", nargs="+", default=SAMPLES, choices=SAMPLES)
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("-p", "--threads", type=int, default=4)
    ap.add_argument(
        "--skin-cells", type=int, default=0, help="subsample skin to N cells (seed 0); 0 = all"
    )
    a = ap.parse_args()
    B, rows = a.bin_dir, []
    for ds in a.samples:
        d = a.workdir / ds
        if ds in MIX:
            mtx, labels, celltype, info = prep_mix(ds, a.workdir)
        else:
            mtx, labels, celltype, info = prep_single(
                ds, a.workdir, a.skin_cells if ds == "skin" else 0
            )
        print(ds, info, flush=True)
        qc, rna = d / "qc.zarr", d / "rna.zarr"
        if not qc.exists():
            c.run([B / "cellQC-rna-rs", "-i", mtx, "-o", qc], d / "qc.log")
        if not rna.exists():
            c.run([B / "cellRNA-rs", "-i", qc, "-o", rna, "-p", a.threads], d / "rna.log")
        for seed in a.seeds:
            paths = {}
            for setting, flags in SETTINGS.items():
                o = d / f"clf_s{seed}_{setting}"
                o.mkdir(exist_ok=True)
                if not (o / "rna.doublet_scores.tsv").exists():
                    c.run(
                        [
                            B / "cellDoublet-rna-rs",
                            "-i",
                            rna,
                            "-o",
                            o / "rna.zarr",
                            "--seed",
                            seed,
                            "-p",
                            a.threads,
                            "--threshold",
                            "auto",
                            *flags,
                        ],
                        o / "rna.log",
                    )
                paths[setting] = o / "rna.doublet_scores.tsv"
                rows += score_rows(ds, setting, seed, paths[setting], labels, celltype)
            rows += pair_rows(ds, seed, paths["knn"], paths["classifier"])
        print(ds, "done", flush=True)
    with open(HERE / "doublet_shareseq_clf.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "setting", "seed", "value", "metric"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
