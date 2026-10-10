"""Independent pure-Python reference for scCountMatrix (PLAN phase 2 gate b).

Transcribed from ArchR (R/CreateArrow.R, R/MatrixTiles.R, master, read 2026-10-10), NOT from the Rust code:
  * BED start is read as `V2 + 1` (1-based), end kept as is            (CreateArrow.R, scanTabix block)
  * keep fragments with minFragSize <= width <= maxFragSize, width = end - start1 + 1
  * drop fragments with start1 < 1 or end > chromLength                (MatrixTiles.R, Check 1/2)
  * both ends are insertions: tile = trunc(pos / tileSize) (0-based here; ArchR adds 1 for R indexing)
  * nTiles = trunc(chromLength / tileSize) + 1
Returns {(barcode, contig, tile): count}.
"""
import collections
import gzip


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
