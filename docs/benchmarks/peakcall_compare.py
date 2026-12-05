#!/usr/bin/env python3
"""Compare two cellPeakCall-atac runs (e.g. --min-cells 50 vs --min-cells auto) on the same data.

usage: peakcall_compare.py LABEL RUN_A RUN_B [--reference PEAKS.bed[.gz]] [--seconds A B]

Each RUN is an cellPeakCall-atac output directory (summary.tsv, union.bed). Prints one TSV row (header with
--header):
  clusters kept/peaks/union windows of each run, the union-set overlap (Jaccard of the 501 bp windows,
  a window of one set counts as shared when it overlaps a window of the other), and, with --reference
  (a peak set called on all cells, e.g. the 10x or SHARE-seq published peaks), the precision (union
  windows that overlap a reference peak), the recall (reference peaks hit by a union window) and the
  mean per-cluster FRiP of the clusters kept by both runs. Seconds are passed in, not measured.
"""
import argparse
import bisect
import gzip
from collections import defaultdict


def read_bed(path):
    d = defaultdict(list)
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and not line.startswith(("#", "track")):
                d[f[0]].append((int(f[1]), int(f[2])))
    for v in d.values():
        v.sort()
    return d


def n_overlapping(a, b):
    """Intervals of a that overlap any interval of b (b sorted; b may overlap itself)."""
    n = 0
    for chrom, ivs in a.items():
        bs = b.get(chrom, [])
        if not bs:
            continue
        ends = []
        m = 0
        for _, e in bs:  # running max of ends so overlapping b intervals still bisect correctly
            m = max(m, e)
            ends.append(m)
        starts = [s for s, _ in bs]
        for s, e in ivs:
            j = bisect.bisect_left(starts, e)  # b intervals starting before e
            if j > 0 and ends[j - 1] > s:
                n += 1
    return n


def count(d):
    return sum(len(v) for v in d.values())


def summary(run):
    rows = {}
    for line in open(f"{run}/summary.tsv").read().splitlines()[1:]:
        f = line.split("\t")
        rows[f[0]] = dict(cells=int(f[1]), fragments=int(f[2]), peaks=int(f[3]), union=int(f[4]), frip=float(f[5]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("label")
    ap.add_argument("run_a")
    ap.add_argument("run_b")
    ap.add_argument("--reference")
    ap.add_argument("--seconds", nargs=2, type=float)
    ap.add_argument("--header", action="store_true")
    a = ap.parse_args()
    sa, sb = summary(a.run_a), summary(a.run_b)
    ua, ub = read_bed(f"{a.run_a}/union.bed"), read_bed(f"{a.run_b}/union.bed")
    ca = [k for k in sa if k != "union"]
    cb = [k for k in sb if k != "union"]
    inter_a = n_overlapping(ua, ub)
    inter_b = n_overlapping(ub, ua)
    na, nb = count(ua), count(ub)
    jac = ((inter_a + inter_b) / 2) / max(1.0, na + nb - (inter_a + inter_b) / 2)
    common = [k for k in ca if k in cb]
    fa = sum(sa[k]["frip"] for k in common) / max(1, len(common))
    fb = sum(sb[k]["frip"] for k in common) / max(1, len(common))
    out = dict(
        dataset=a.label, clusters_a=len(ca), clusters_b=len(cb), peaks_a=sum(sa[k]["peaks"] for k in ca),
        peaks_b=sum(sb[k]["peaks"] for k in cb), union_a=na, union_b=nb, union_jaccard=f"{jac:.3f}",
        a_in_b=f"{inter_a / max(1, na):.3f}", b_in_a=f"{inter_b / max(1, nb):.3f}",
        frip_common_a=f"{fa:.3f}", frip_common_b=f"{fb:.3f}",
    )
    if a.reference:
        ref = read_bed(a.reference)
        ref = {c: v for c, v in ref.items() if c in ua or c in ub}  # one-chromosome runs: score that chromosome
        nref = count(ref)
        for tag, u, n in (("a", ua, na), ("b", ub, nb)):
            out[f"precision_{tag}"] = f"{n_overlapping(u, ref) / max(1, n):.3f}"
            out[f"recall_{tag}"] = f"{n_overlapping(ref, u) / max(1, nref):.3f}"
    if a.seconds:
        out["seconds_a"], out["seconds_b"] = f"{a.seconds[0]:.0f}", f"{a.seconds[1]:.0f}"
    if a.header:
        print("\t".join(out))
    print("\t".join(str(v) for v in out.values()))
    skipped = [k for k in ca if k not in cb]
    if skipped:
        print("# kept by A, skipped by B:", ", ".join(
            f"{k} ({sa[k]['cells']} cells, {sa[k]['fragments']} frags, {sa[k]['peaks']} peaks, FRiP {sa[k]['frip']:.3f})"
            for k in skipped))


if __name__ == "__main__":
    main()
