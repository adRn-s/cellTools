"""Independent pure-Python reference for cellCountMatrix-atac (PLAN phase 2 gate b).

Transcribed from ArchR (R/CreateArrow.R, R/MatrixTiles.R, R/MatrixFeatures.R, master, read 2026-10-10), NOT from the Rust code:
  * BED start is read as `V2 + 1` (1-based), end kept as is            (CreateArrow.R, scanTabix block)
  * keep fragments with minFragSize <= width <= maxFragSize, width = end - start1 + 1
  * drop fragments with start1 < 1 or end > chromLength                (MatrixTiles.R, Check 1/2)
  * both ends are insertions: tile = trunc(pos / tileSize) (0-based here; ArchR adds 1 for R indexing)
  * nTiles = trunc(chromLength / tileSize) + 1
  * peaks: insertion counted for every peak containing it, strand ignored, overlaps all count
    (MatrixFeatures.R: strand(features) <- "*", findOverlaps on width-1 insertion ranges)
Returns {(barcode, contig, tile): count} for tiles, {(barcode, feature): count} for peaks and TSS.
"""
import collections
import gzip
import re

import numpy as np


def reference_counts(frag_gz, chrom_sizes, contigs, tile=500, min_frag=10, max_frag=2000, barcodes=None):
    out = collections.Counter()
    sizes = dict(chrom_sizes)
    with gzip.open(frag_gz, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            c, s, e, bc = line.split("\t", 4)[:4]
            if c not in contigs or (barcodes is not None and bc not in barcodes):
                continue
            s1, e = int(s) + 1, int(e)
            w = e - s1 + 1
            if w < min_frag or w > max_frag or s1 < 1 or e > sizes[c]:
                continue
            out[(bc, c, s1 // tile)] += 1
            out[(bc, c, e // tile)] += 1
    return out


def _fragments(frag_gz, chrom_sizes, contigs, min_frag, max_frag, barcodes):
    """Yield (barcode, contig, start1, end) for fragments that pass the same filters as reference_counts."""
    sizes = dict(chrom_sizes)
    with gzip.open(frag_gz, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            c, s, e, bc = line.split("\t", 4)[:4]
            if c not in contigs or (barcodes is not None and bc not in barcodes):
                continue
            s1, e = int(s) + 1, int(e)
            w = e - s1 + 1
            if w < min_frag or w > max_frag or s1 < 1 or e > sizes[c]:
                continue
            yield bc, c, s1, e


def _count_against_features(frags, feats):
    """frags: iterable of (bc, contig, start1, end). feats: {contig: (lo_array, hi_array, names)}, 1-based inclusive.

    Each insertion (both fragment ends) increments every feature whose [lo, hi] contains it.
    Vectorised per insertion with numpy; the rule is still a plain containment test.
    """
    out = collections.Counter()
    for bc, c, s1, e in frags:
        if c not in feats:
            continue
        lo, hi, names = feats[c]
        for p in (s1, e):
            for i in np.nonzero((lo <= p) & (hi >= p))[0]:
                out[(bc, names[i])] += 1
    return out


def reference_peak_counts(frag_gz, chrom_sizes, contigs, peaks_bed, min_frag=10, max_frag=2000, barcodes=None):
    """Peaks: BED line (chrom, s0, e), 0-based half-open. Insertion p (1-based) is in the peak iff s0 + 1 <= p <= e.

    Peak name = "chrom:s0-e" as written. Peaks on contigs outside `contigs` are dropped.
    Returns {(barcode, peak_name): count}.
    """
    per = collections.defaultdict(lambda: ([], [], []))
    with open(peaks_bed) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] not in contigs:
                continue
            lo, hi, names = per[f[0]]
            lo.append(int(f[1]) + 1)
            hi.append(int(f[2]))
            names.append(f"{f[0]}:{f[1]}-{f[2]}")
    feats = {c: (np.array(lo), np.array(hi), names) for c, (lo, hi, names) in per.items()}
    frags = _fragments(frag_gz, chrom_sizes, contigs, min_frag, max_frag, barcodes)
    return _count_against_features(frags, feats)


def reference_tss_counts(frag_gz, chrom_sizes, contigs, gtf, flank=2000, min_frag=10, max_frag=2000, barcodes=None):
    """TSS windows from GTF `gene` records. TSS = start for '+', end for '-'.

    Window = [tss - flank, tss + flank] clipped to [1, chrom length] (1-based inclusive).
    Feature name = gene_id. Genes on contigs outside `contigs` dropped. Returns {(barcode, gene_id): count}.
    """
    sizes = dict(chrom_sizes)
    per = collections.defaultdict(lambda: ([], [], []))
    opener = gzip.open if str(gtf).endswith(".gz") else open
    with opener(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene" or f[0] not in contigs:
                continue
            m = re.search(r'gene_id "([^"]+)"', f[8])
            if m is None:
                raise ValueError(f"gene without gene_id: {line!r}")
            tss = int(f[3]) if f[6] == "+" else int(f[4])
            lo, hi, names = per[f[0]]
            lo.append(max(1, tss - flank))
            hi.append(min(sizes[f[0]], tss + flank))
            names.append(m.group(1))
    feats = {c: (np.array(lo), np.array(hi), names) for c, (lo, hi, names) in per.items()}
    frags = _fragments(frag_gz, chrom_sizes, contigs, min_frag, max_frag, barcodes)
    return _count_against_features(frags, feats)


def reference_bam_counts(bam, chrom_sizes, contig, tag="CB", tile=500, min_frag=10, max_frag=2000,
                         offset_plus=4, offset_minus=-5, min_mapq=0, drop_dup=False, barcodes=None):
    """Independent pysam reference for the BAM path (ArchR R/CreateArrow.R, read 2026-10-10, width rule 2026-10-14).

    ArchR keeps proper-pair, forward-strand records (one record per pair) and sets, with pos 1-based:
        start = pos + offsetPlus (4);  end = pos + abs(isize) - 1 + offsetMinus (-5)
    then the same size / chromosome-bound filters as for fragments, plus `.bamToTmp`'s hard-coded
    `end - start >= 10` (width >= 11) on top of the size window. No MAPQ or duplicate filter in ArchR;
    `min_mapq` and `drop_dup` are opt-in additions. Barcode comes from `tag` (ArchR uses the read name).
    """
    import pysam

    length = dict(chrom_sizes)[contig]
    out = collections.Counter()
    with pysam.AlignmentFile(str(bam), "rb") as fh:
        for r in fh.fetch(contig):
            if not r.is_proper_pair or r.is_reverse or not r.has_tag(tag):
                continue
            if r.mapping_quality < min_mapq or (drop_dup and r.is_duplicate):
                continue
            bc = r.get_tag(tag)
            if barcodes is not None and bc not in barcodes:
                continue
            pos = r.reference_start + 1
            s1 = pos + offset_plus
            e = pos + abs(r.template_length) - 1 + offset_minus
            w = e - s1 + 1
            if e - s1 < 10 or s1 < 1 or e < s1 or w < min_frag or w > max_frag or e > length:
                continue
            out[(bc, contig, s1 // tile)] += 1
            out[(bc, contig, e // tile)] += 1
    return out
