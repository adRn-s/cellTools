"""scSplit: split a 10x fragments file or a CB-tagged BAM into one file per cluster.

Why: downstream deepTools (bamCoverage, computeMatrix, plotHeatmap) assume one
BAM per sample. scSplit turns one single-cell file into one file per cluster
(pseudobulk) so those tools work unchanged.

Behaviour and limits (keep in sync with README):

* Barcodes not in the cluster file are dropped silently. BAM reads without the
  barcode tag are dropped too.
* Clusters with no matching barcodes produce no output file.
* Exit code is non-zero only if nothing matched or file limits are too low.
* Barcodes are matched as exact strings. Normalise before calling.
* BAM input is streamed once (``until_eof``): no index required, input order is
  kept, so sorted in -> sorted out. All clusters are written in one pass, so
  one output handle per cluster stays open. The soft ``RLIMIT_NOFILE`` is raised
  to the hard limit at start (no root needed); if even the hard limit cannot hold
  one handle per cluster (+ ``_FD_RESERVE``), scSplit exits before writing anything.
* Fragments input must be bgzip + tabix (``-p bed``); barcode is column 4.
* Cluster labels become file names via ``_safe``: ASCII alphanumerics and ``-_.`` are
  preserved, anything else becomes ``_``. Labels that collide after this are rejected.
"""

import argparse
import csv
import resource
import sys
from pathlib import Path

import pysam

_FD_RESERVE = 64  # stdio, input file, index, python internals


def raise_nofile(n_clusters):
    """Raise the soft open-file limit to the hard limit; return the new soft limit.

    Exits with a message if one handle per cluster plus ``_FD_RESERVE`` does not fit
    under the hard limit.
    """
    need = n_clusters + _FD_RESERVE
    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    if hard != resource.RLIM_INFINITY and need > hard:
        sys.exit(
            f"{n_clusters} clusters need ~{need} open files but the hard limit is {hard}; "
            "ask an admin to raise it (ulimit -Hn) or merge clusters"
        )
    if soft != resource.RLIM_INFINITY and soft < need:
        soft = hard if hard != resource.RLIM_INFINITY else need
        resource.setrlimit(resource.RLIMIT_NOFILE, (soft, hard))
    return soft


def read_clusters(path):
    """Read a headerless ``barcode<TAB>cluster`` file into ``{barcode: cluster}``.

    Blank lines and lines starting with ``#`` are skipped. A barcode listed
    twice keeps its last cluster. Raises ``ValueError`` on a row that does not
    have exactly 2 columns, or when two cluster labels collide after
    sanitising (see ``_safe``).
    """
    out = {}
    with open(path, newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            if len(row) != 2:
                raise ValueError(f"{path}: expected 2 columns, got {len(row)}: {row}")
            out[row[0]] = row[1]
    seen = {}
    for cl in set(out.values()):
        other = seen.setdefault(_safe(cl), cl)
        if other != cl:
            raise ValueError(f"{path}: clusters {other!r} and {cl!r} both map to file name {_safe(cl)!r}")
    return out


def _safe(name):
    """Make a cluster label safe as a file name: keep alphanumeric characters and [._-],
    else replace with ``_``.
    """
    return "".join(c if (c.isalnum() and c.isascii()) or c in "-_." else "_" for c in name)


def split_bam(bam, clusters, outdir, tag="CB"):
    """Write one indexed BAM per cluster to ``outdir``; return ``{cluster: n_reads}``."""
    outdir.mkdir(parents=True, exist_ok=True)
    counts = {}
    outs = {}
    with pysam.AlignmentFile(bam, "rb") as src:
        try:
            for read in src.fetch(until_eof=True):
                if not read.has_tag(tag):
                    continue
                cl = clusters.get(read.get_tag(tag))
                if cl is None:
                    continue
                if cl not in outs:
                    outs[cl] = pysam.AlignmentFile(
                        str(outdir / f"{_safe(cl)}.bam"), "wb", template=src
                    )
                outs[cl].write(read)
                counts[cl] = counts.get(cl, 0) + 1
        finally:
            for fh in outs.values():
                fh.close()
    for cl in outs:
        pysam.index(str(outdir / f"{_safe(cl)}.bam"))
    return counts


def split_fragments(frag, clusters, outdir):
    """Write one bgzip+tabix fragments file per cluster; return ``{cluster: n_lines}``."""
    outdir.mkdir(parents=True, exist_ok=True)
    counts = {}
    outs = {}
    try:
        with pysam.TabixFile(frag) as src:
            for line in src.fetch():
                f = line.split("\t", 4)
                cl = clusters.get(f[3])
                if cl is None:
                    continue
                if cl not in outs:
                    outs[cl] = pysam.BGZFile(str(outdir / f"{_safe(cl)}.fragments.tsv.gz"), "wb")
                outs[cl].write((line + "\n").encode())
                counts[cl] = counts.get(cl, 0) + 1
    finally:
        for fh in outs.values():
            fh.close()
    for cl in outs:
        pysam.tabix_index(
            str(outdir / f"{_safe(cl)}.fragments.tsv.gz"), preset="bed", force=True
        )
    return counts


def main(argv=None):
    p = argparse.ArgumentParser(
        prog="scSplit",
        description="Split a CB-tagged BAM or 10x fragments.tsv.gz into one file per cluster.",
    )
    p.add_argument("--input", "-i", required=True, help="BAM (.bam) or tabix-indexed fragments (.tsv.gz)")
    p.add_argument("--clusters", "-c", required=True, help="TSV: barcode<TAB>cluster")
    p.add_argument("--outdir", "-o", required=True, type=Path)
    p.add_argument("--tag", default="CB", help="BAM barcode tag (default CB)")
    p.add_argument("--no-overwrite", action="store_true",
                   help="fail if any output file already exists (default: overwrite)")
    a = p.parse_args(argv)

    clusters = read_clusters(a.clusters)
    raise_nofile(len(set(clusters.values())))
    if a.no_overwrite:
        suffix = ".bam" if a.input.endswith(".bam") else ".fragments.tsv.gz"
        clash = sorted(str(a.outdir / f"{_safe(cl)}{suffix}") for cl in set(clusters.values())
                       if (a.outdir / f"{_safe(cl)}{suffix}").exists())
        if clash:
            sys.exit(f"--no-overwrite: {len(clash)} output file(s) exist, e.g. {clash[0]}")
    if a.input.endswith(".bam"):
        counts = split_bam(a.input, clusters, a.outdir, a.tag)
    else:
        counts = split_fragments(a.input, clusters, a.outdir)
    for cl, n in sorted(counts.items()):
        print(f"{cl}\t{n}", file=sys.stderr)
    if not counts:
        sys.exit("no records matched any barcode in --clusters")


if __name__ == "__main__":
    main()
