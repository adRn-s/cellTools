#!/usr/bin/env python3
"""How many cells (fragments) does MACS3 need for stable peaks?

Takes the cells of one large cluster, writes their Tn5 insertion sites (as cellPeakCall-atac does), then for
each n in a ladder subsamples n cells (several seeds), calls peaks with the cellPeakCall-atac MACS3 settings
and compares the 501 bp union windows with those of the full cluster:
  recall   = fraction of the full-cluster windows (top-1000 by -log10 q) found at the subsample
  jaccard  = Jaccard of the two window sets (window = summit +- 250, overlap = any bp)
  rep_jaccard = Jaccard of the windows of two disjoint subsamples of n cells (reproducibility;
                needs 2n <= cells, else NA)
With --reference BED (peaks called on all cells), also prec_top1000 / prec_all: the fraction of the
subsample's 1000 most significant peaks (all peaks) whose summit lies in a reference peak. Unlike recall
and Jaccard this does not compare with the full cluster, so it keeps its meaning when the cluster is shallow.
Output: TSV with n_cells, fragments, peaks, recall, jaccard, per seed.

usage: peakcall_depth.py FRAGMENTS.tsv.gz CLUSTERS.tsv CLUSTER CHROM OUT.tsv [--macs3 macs3] [--chrom-sizes F]
CLUSTERS.tsv is barcode<TAB>cluster. Restrict to one chromosome to keep it quick (gsize = its length).
"""
import argparse
import gzip
import random
import subprocess
import tempfile
import time
from pathlib import Path


def read_clusters(path, want):
    out = set()
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) == 2 and f[1] == want:
            out.add(f[0])
    return out


def load_sites(frag, barcodes, chrom):
    per = {}
    with gzip.open(frag, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c, s, e, bc = line.rstrip("\n").split("\t")[:4]
            if c != chrom or bc not in barcodes:
                continue
            per.setdefault(bc, []).append((int(s), int(e)))
    return per


def macs(macs3, bcs, per, chrom, gsize, tmp, name, q=0.05):
    bed = Path(tmp) / f"{name}.bed"
    nfr = 0
    with open(bed, "w") as w:
        for b in bcs:
            for s, e in per.get(b, ()):
                if e <= s:
                    continue
                w.write(f"{chrom}\t{s}\t{s + 1}\n{chrom}\t{e - 1}\t{e}\n")
                nfr += 1
    subprocess.run(
        [macs3, "callpeak", "-t", str(bed), "-f", "BED", "-g", str(gsize), "--nomodel", "--shift", "-75",
         "--extsize", "150", "-q", str(q), "--keep-dup", "all", "-n", name, "--outdir", str(tmp)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    peaks = []
    for line in open(Path(tmp) / f"{name}_peaks.narrowPeak"):
        f = line.split("\t")
        peaks.append((int(f[1]) + int(f[9]), float(f[8])))
    return nfr, peaks


def read_ref(path, chrom):
    import gzip as gz
    op = gz.open if str(path).endswith(".gz") else open
    iv = []
    with op(path, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 3 and f[0] == chrom:
                iv.append((int(f[1]), int(f[2])))
    iv.sort()
    out = []
    for s_, e in iv:
        if out and s_ <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s_, e])
    return [s_ for s_, _ in out], [e for _, e in out]


def precision(peaks, ref, top=None):
    import bisect
    st, en = ref
    ps = sorted(peaks, key=lambda p: -p[1])
    if top:
        ps = ps[:top]
    if not ps:
        return float("nan")
    h = 0
    for s_, _ in ps:
        i = bisect.bisect_right(st, s_) - 1
        h += i >= 0 and s_ < en[i]
    return h / len(ps)


def windows(peaks, width=501):
    """Greedy non-overlapping windows by significance (as cellPeakCall-atac's union)."""
    kept = []
    for s, q in sorted(peaks, key=lambda p: -p[1]):
        if all(abs(s - k) >= width for k, _ in kept):
            kept.append((s, q))
    return kept


def overlap(a, b, width=501):
    """Number of windows of a that overlap a window of b."""
    bs = sorted(x for x, _ in b)
    import bisect
    n = 0
    for s, _ in a:
        i = bisect.bisect_left(bs, s - width + 1)
        if i < len(bs) and bs[i] <= s + width - 1:
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fragments")
    ap.add_argument("clusters")
    ap.add_argument("cluster")
    ap.add_argument("chrom")
    ap.add_argument("out")
    ap.add_argument("--macs3", default="macs3")
    ap.add_argument("--chrom-sizes", default="data/reference/GRCh38.chrom.sizes")
    ap.add_argument("--ladder", default="10,20,30,50,75,100,150,200,300,500,800")
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--reference", help="BED of peaks called on all cells (adds prec_* columns)")
    a = ap.parse_args()
    gsize = next(int(ln.split("\t")[1]) for ln in open(a.chrom_sizes) if ln.split("\t")[0] == a.chrom)
    bcs = sorted(read_clusters(a.clusters, a.cluster))
    ref = read_ref(a.reference, a.chrom) if a.reference else None
    per = load_sites(a.fragments, set(bcs), a.chrom)
    bcs = [b for b in bcs if b in per]
    print(f"cluster {a.cluster}: {len(bcs)} cells with fragments on {a.chrom}")
    with tempfile.TemporaryDirectory() as tmp:
        nfr, full = macs(a.macs3, bcs, per, a.chrom, gsize, tmp, "full")
        fw = windows(full)
        top = fw[:1000]
        print(f"full: {nfr} fragments, {len(full)} peaks, {len(fw)} windows")
        with open(a.out, "w") as o:
            o.write("n_cells\tseed\tfragments\tpeaks\twindows\trecall_top1000\tjaccard\trep_jaccard\tprec_top1000\tprec_all\tseconds\n")
            for n in [int(x) for x in a.ladder.split(",")] + [len(bcs)]:
                if n > len(bcs):
                    continue
                for seed in range(a.seeds if n < len(bcs) else 1):
                    rng = random.Random(seed)
                    both = rng.sample(bcs, min(len(bcs), 2 * n))
                    sub = both[:n]
                    t = time.time()
                    f, p = macs(a.macs3, sub, per, a.chrom, gsize, tmp, f"s{n}_{seed}")
                    w = windows(p)
                    sec = time.time() - t
                    pt = pa = "NA"
                    if ref:
                        pt, pa = f"{precision(p, ref, 1000):.4f}", f"{precision(p, ref):.4f}"
                    hit = overlap(top, w)
                    inter = overlap(w, fw)  # windows of sub overlapping full (approx intersection)
                    union = len(w) + len(fw) - inter
                    rep = "NA"
                    if 2 * n <= len(bcs):
                        _, p2 = macs(a.macs3, both[n:], per, a.chrom, gsize, tmp, f"r{n}_{seed}")
                        w2 = windows(p2)
                        i2 = overlap(w, w2)
                        rep = f"{i2 / max(1, len(w) + len(w2) - i2):.4f}"
                    o.write(f"{n}\t{seed}\t{f}\t{len(p)}\t{len(w)}\t{hit / max(1, len(top)):.4f}\t"
                            f"{inter / max(1, union):.4f}\t{rep}\t{pt}\t{pa}\t{sec:.1f}\n")
                    o.flush()


if __name__ == "__main__":
    main()
