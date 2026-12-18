#!/usr/bin/env python
"""cellDoublet-amulet by fragment depth on genotype-labelled ATAC.  (doublet_amulet_depth.md)

    CELLTOOLS_DATA=<data dir> python docs/benchmarks/doublet_amulet_depth.py WORKDIR --bin-dir DIR

Datasets: ArchR cell-line mixes High and Low (hg19; cells = barcodes with >= 3000 / 10000 / 20000 fragments from the fragcounts tables)
and HAEC multiome lanes 1-7 (hg38; run A = all filtered barcodes, runs B/C = barcodes with >= 10000 / >= 20000 counted fragments of run A).
Every cut-off is a separate run (the null is refitted on the cells of that run); one more table scores run A by band of counted fragments.
AMULET is deterministic and has no seed: one value per cell. demuxlet SNG/DBL calls (AMB dropped) only score the output.
Writes doublet_amulet_depth.tsv.
"""
import argparse
import csv
import gzip
import urllib.request
from pathlib import Path

import doublet_gaps_common as c

HERE = Path(__file__).resolve().parent
BANDS = [(0, 5000), (5000, 10000), (10000, 20000), (20000, 10**9)]
CUTS = [10000, 20000]
BLACKLIST_URL = "https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz"
HEADER = ["dataset", "scope", "n_cells", "n_dbl", "called", "precision", "recall", "auc", "ap"]


def hg38_blacklist(work):
    bed = work / "hg38-blacklist.v2.bed"
    if not bed.exists():
        gz = work / (bed.name + ".gz")
        urllib.request.urlretrieve(BLACKLIST_URL, gz)
        bed.write_bytes(gzip.open(gz).read())
    return bed


def amulet(B, w, name, cells, frags, chrom, blacklist, threads):
    """cells txt -> 5 kb tiles -> AMULET. Returns the overlaps TSV rows keyed by barcode and the scores TSV path."""
    zarr, out = w / f"{name}.counts.zarr", w / f"{name}.amulet.zarr"
    if not (w / f"{name}.amulet.doublet_scores.tsv").exists():
        c.run([B / "cellCountMatrix-atac-rs", "-i", frags, "-o", zarr, "--chrom-sizes", chrom, "--barcodes", cells, "--bins", 5000, "-p", threads],
              w / f"{name}.counts.log")
        c.run([B / "cellDoublet-amulet-rs", "-i", zarr, "-f", frags, "-o", out, "--blacklist", blacklist], w / f"{name}.amulet.log")
    return w / f"{name}.amulet.doublet_scores.tsv"


def score(ds, scope, scores_tsv, labels, keep=None):
    bcs, s, pred, y = c.scored_vs_labels(scores_tsv, labels)
    if keep is not None:
        sel = [i for i, b in enumerate(bcs) if b in keep]
        s, pred, y = s[sel], pred[sel], y[sel]
    p, r, _ = c.prf(pred, y)
    return [ds, scope, len(y), int(y.sum()), int(pred.sum()), round(p, 4), round(r, 4), round(c.auc(s, y), 4), round(c.ap(s, y), 4)]


def depth_rows(ds, base_scores, overlaps_tsv, labels, rows):
    depth = {r["barcode"]: int(r["n_fragments"]) for r in c.read_tsv(overlaps_tsv)}
    for lo, hi in BANDS:
        keep = {b for b, n in depth.items() if lo <= n < hi}
        rows.append(score(ds, f"band_{lo}_{'inf' if hi >= 10**9 else hi}", base_scores, labels, keep))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--bin-dir", type=Path, required=True)
    ap.add_argument("-p", "--threads", type=int, default=4)
    a = ap.parse_args()
    B, W, rows = a.bin_dir, a.workdir, []
    for lib in ("Low", "High"):
        w = W / f"archr_{lib}"
        w.mkdir(parents=True, exist_ok=True)
        frags = c.ARCHR / f"GSE162690_CellLine_{lib}Loading.fragments.tsv.gz"
        labels = c.read_labels(c.ARCHR / f"GSE162690_demuxlet_CellLine{lib}_mergedBAMs.best.txt.gz")
        counts = {r[0]: int(r[1]) for r in (ln.split("\t") for ln in (c.DV / "archr" / f"{lib}.fragcounts.tsv").read_text().splitlines())}
        scores = {}
        for cut in [3000, *CUTS]:
            cells = w / f"cells{cut}.txt"
            cells.write_text("".join(b + "\n" for b, n in counts.items() if n >= cut))
            scores[cut] = amulet(B, w, f"c{cut}", cells, frags, c.DV / "archr" / "hg19.chrom.sizes", c.DV / "archr" / "hg19.blacklist.bed", a.threads)
            rows.append(score(f"archr_{lib}", f"cut_ge{cut}", scores[cut], labels))
        depth_rows(f"archr_{lib}", scores[3000], w / "c3000.amulet.doublet_overlaps.tsv", labels, rows)
        print(lib, "done", flush=True)
    bl = hg38_blacklist(W)
    for lane in c.LANES:
        w = W / f"lane{lane}"
        f = c.lane_files(lane)
        labels = c.read_labels(f["best"])
        st = c.prep_lane(lane, W, B, a.threads, rna_stores=False)
        chrom = c.DV / "haec" / "hg38.chrom.sizes"
        base = amulet(B, w, "A", st["cells"], f["frags"], chrom, bl, a.threads)
        rows.append(score(f"haec_lane{lane}", "all", base, labels))
        depth = {r["barcode"]: int(r["n_fragments"]) for r in c.read_tsv(w / "A.amulet.doublet_overlaps.tsv")}
        for cut in CUTS:
            cells = w / f"cells_ge{cut}.txt"
            cells.write_text("".join(b + "\n" for b, n in depth.items() if n >= cut))
            sc = amulet(B, w, f"ge{cut}", cells, f["frags"], chrom, bl, a.threads)
            rows.append(score(f"haec_lane{lane}", f"cut_ge{cut}", sc, labels))
        depth_rows(f"haec_lane{lane}", base, w / "A.amulet.doublet_overlaps.tsv", labels, rows)
        print(f"lane {lane} done", flush=True)
    with open(HERE / "doublet_amulet_depth.tsv", "w", newline="") as fh:
        wr = csv.writer(fh, delimiter="\t", lineterminator="\n")
        wr.writerow(HEADER)
        wr.writerows(rows)


if __name__ == "__main__":
    main()
