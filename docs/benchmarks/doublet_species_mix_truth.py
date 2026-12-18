#!/usr/bin/env python
"""Can the SHARE-seq species-mix RNA samples give cell-type labels plus doublet truth for cellDoublet-rna?  (doublet_rna_celltype_labels.md)

    CELLTOOLS_DATA=<data dir> python docs/benchmarks/doublet_species_mix_truth.py

For GM12878 + 3T3 and K562 + Raw 264.7 the RNA counts exist as separate hg19 and mm10 files (GSE140203, GSM4156604-607). Per barcode
(union of both files, >= 200 UMI in total) this writes the distribution of the human UMI fraction into doublet_species_mix_truth.tsv.
A cross-species doublet would sit between the two species peaks.
"""
import csv
import gzip
import os
from pathlib import Path

import numpy as np

RAW = Path(os.environ.get("CELLTOOLS_DATA", Path(__file__).resolve().parents[2] / "data")) / "shareseq" / "raw"
SETS = {
    "GM12878_3T3": ("GSM4156604_GM12878.3T3.rna.hg19.counts.txt.gz", "GSM4156605_GM12878.3T3.rna.mm10.counts.txt.gz"),
    "K562_Raw264.7": ("GSM4156606_K562.Raw.rna.hg19.counts.txt.gz", "GSM4156607_K562.Raw.rna.mm10.counts.txt.gz"),
}
MIN_UMI = 200
BINS = np.linspace(0, 1, 11)


def totals(path):
    with gzip.open(RAW / path, "rt") as f:
        barcodes = f.readline().rstrip("\n").split("\t")[1:]
        tot = np.zeros(len(barcodes))
        for line in f:
            tot += np.array(line.rstrip("\n").split("\t")[1:], dtype=np.int32)
    return dict(zip(barcodes, tot))


def main():
    rows = []
    for name, (hg, mm) in SETS.items():
        h, m = totals(hg), totals(mm)
        bcs = sorted(set(h) | set(m))
        hv = np.array([h.get(b, 0) for b in bcs])
        mv = np.array([m.get(b, 0) for b in bcs])
        keep = hv + mv >= MIN_UMI
        frac = hv[keep] / (hv[keep] + mv[keep])
        counts = np.histogram(frac, bins=BINS)[0]
        rows += [(name, f"{lo:.1f}", f"{hi:.1f}", int(n), len(bcs), int(keep.sum())) for lo, hi, n in zip(BINS[:-1], BINS[1:], counts)]
    with open(Path(__file__).with_suffix(".tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "human_frac_lo", "human_frac_hi", "n_cells", "n_barcodes_union", "n_cells_ge200umi"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
