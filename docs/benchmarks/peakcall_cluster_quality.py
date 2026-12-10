#!/usr/bin/env python3
"""Per-cluster peak quality against a reference peak set, as a function of cluster depth.

usage: peakcall_cluster_quality.py RUN_DIR REFERENCE.bed[.gz] [GENOME_BP]

The reference is cut to the chromosomes of the run (union.bed); GENOME_BP is their total length.

RUN_DIR is an cellPeakCall-atac output (summary.tsv, clusters/*.narrowPeak). For each cluster: cells,
fragments, MACS3 peaks, the fraction of its peak summits that fall in a reference peak (precision_all),
the same for its 1000 most significant peaks (precision_top1000), and the enrichment over chance
(precision / fraction of the genome the reference covers). Shallow clusters give long lists of peaks
with precision near chance: that is the noise the `auto` rule keeps out of the union.
"""
import bisect
import gzip
import sys
from collections import defaultdict


def read_bed(path):
    d = defaultdict(list)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 3 and not line.startswith(("#", "track")):
                d[f[0]].append((int(f[1]), int(f[2])))
    merged = {}
    for c, v in d.items():
        v.sort()
        out = []
        for s, e in v:
            if out and s <= out[-1][1]:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s, e])
        merged[c] = ([s for s, _ in out], [e for _, e in out])
    return merged


def hit(ref, chrom, pos):
    st, en = ref.get(chrom, ([], []))
    i = bisect.bisect_right(st, pos) - 1
    return i >= 0 and pos < en[i]


def main():
    run, refp = sys.argv[1], sys.argv[2]
    genome = float(sys.argv[3]) if len(sys.argv) > 3 else 2.7e9
    ref = read_bed(refp)
    seen = {ln.split("\t")[0] for ln in open(f"{run}/union.bed")}
    ref = {c: v for c, v in ref.items() if c in seen}  # a one-chromosome run is scored on that chromosome
    covered = sum(e - s for st, en in ref.values() for s, e in zip(st, en))
    chance = covered / genome
    print(f"# reference covers {covered / 1e6:.1f} Mb = {chance:.3f} of the genome")
    print("cluster\tcells\tfragments\tpeaks\tprecision_all\tprecision_top1000\tenrichment_top1000")
    rows = [ln.split("\t") for ln in open(f"{run}/summary.tsv").read().splitlines()[1:]]
    for r in rows:
        if r[0] == "union":
            continue
        peaks = []
        safe = "".join(ch if ch.isascii() and (ch.isalnum() or ch in "-_.") else "_" for ch in r[0])
        for line in open(f"{run}/clusters/{safe}.narrowPeak"):
            f = line.split("\t")
            peaks.append((float(f[8]), f[0], int(f[1]) + int(f[9])))
        peaks.sort(reverse=True)
        h_all = sum(hit(ref, c, p) for _, c, p in peaks)
        h_top = sum(hit(ref, c, p) for _, c, p in peaks[:1000])
        top = max(1, min(1000, len(peaks)))
        pa = h_all / max(1, len(peaks))
        pt = h_top / top
        print(f"{r[0]}\t{r[1]}\t{r[2]}\t{len(peaks)}\t{pa:.3f}\t{pt:.3f}\t{pt / chance:.1f}")


if __name__ == "__main__":
    main()
