"""Build the tutorial data bundle (`pbmc3k_chr21.tar.gz`) from the full 10x PBMC 3k Multiome download.

Run once by a maintainer, then upload the tarball to Zenodo. Users of the tutorial never run this.

    python docs/tutorials/make_tutorial_data.py [--data data/pbmc_granulocyte_sorted_3k] \
        [--gtf data/reference/gencode.v32.annotation.gtf.gz] [--out docs/tutorials/pbmc3k_chr21.tar.gz]

Inputs are the files listed in docs/DATA.md. Bundle contents (chr21 only):

    fragments.tsv.gz(.tbi)   fragments of the 10x cell-called barcodes + low-quality barcodes
    peaks.bed                10x peaks on chr21
    genes.gtf.gz             GENCODE v32 records on chr21
    chrom.sizes              chr21 only
    clusters.tsv             10x graph-based clusters (barcode<TAB>cluster, cells only)
    cell_calls.tsv           barcode<TAB>is_cell (10x call), for comparing against scQC filtering
"""
import argparse
import collections
import csv
import gzip
import tarfile
import tempfile
from pathlib import Path

import pysam

CHROM = "chr21"
CHROM_LEN = 46709983
MIN_FRAGS_NONCELL = 5  # non-cell barcodes with fewer chr21 fragments are dropped (2.4M ambient barcodes otherwise)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data", default="data/pbmc_granulocyte_sorted_3k")
    p.add_argument("--gtf", default="data/reference/gencode.v32.annotation.gtf.gz")
    p.add_argument("--out", default="docs/tutorials/pbmc3k_chr21.tar.gz")
    a = p.parse_args()
    d = Path(a.data)
    pre = d / "pbmc_granulocyte_sorted_3k_"

    # barcode universe
    is_cell = {}
    with open(f"{pre}per_barcode_metrics.csv") as f:
        for r in csv.DictReader(f):
            is_cell[r["barcode"]] = int(r["is_cell"])
    counts = collections.Counter(
        line.split("\t", 4)[3] for line in pysam.TabixFile(f"{pre}atac_fragments.tsv.gz").fetch(CHROM)
    )
    keep = {b for b, n in counts.items() if is_cell.get(b, 0) == 1 or n >= MIN_FRAGS_NONCELL}

    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        # fragments (keep input order, all 5 columns verbatim)
        raw = t / "fragments.tsv"
        with open(raw, "w") as out:
            for line in pysam.TabixFile(f"{pre}atac_fragments.tsv.gz").fetch(CHROM):
                if line.split("\t", 4)[3] in keep:
                    out.write(line + "\n")
        pysam.tabix_index(str(raw), preset="bed", force=True)  # writes fragments.tsv.gz + .tbi, removes raw
        # peaks
        with open(f"{pre}atac_peaks.bed") as src, open(t / "peaks.bed", "w") as out:
            out.writelines(l for l in src if l.startswith(CHROM + "\t"))
        # genes
        with gzip.open(a.gtf, "rt") as src, gzip.open(t / "genes.gtf.gz", "wt") as out:
            out.writelines(l for l in src if l.startswith(("#", CHROM + "\t")))
        (t / "chrom.sizes").write_text(f"{CHROM}\t{CHROM_LEN}\n")
        # clusters (cells only; 10x file)
        (t / "clusters.tsv").write_text(Path(d / "clusters_graphclust.tsv").read_text())
        # 10x cell calls for the kept barcodes
        with open(t / "cell_calls.tsv", "w") as out:
            out.writelines(f"{b}\t{is_cell.get(b, 0)}\n" for b in sorted(keep))

        with tarfile.open(a.out, "w:gz") as tar:
            for name in ["fragments.tsv.gz", "fragments.tsv.gz.tbi", "peaks.bed", "genes.gtf.gz",
                         "chrom.sizes", "clusters.tsv", "cell_calls.tsv"]:
                tar.add(t / name, arcname=f"pbmc3k_chr21/{name}")

    n_cells = sum(is_cell.get(b, 0) for b in keep)
    print(f"{a.out}: {len(keep)} barcodes ({n_cells} cell-called, {len(keep) - n_cells} other), "
          f"{Path(a.out).stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
