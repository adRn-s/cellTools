"""Fetch a chr3 + chr18 + chr19 slice of the 10x GEM-X Multiome "10k Human Brain" dataset for the tutorial.

Nothing is re-hosted: files come from 10x Genomics and GENCODE. The fragments file (2.9 GB) is NOT downloaded
in full; only the selected chromosomes are read through tabix range requests (about 15% of the file).

    python make_brain10k_data.py [--out tutorial_work/brain10k]

Output directory:

    fragments.tsv.gz(.tbi)   fragments of the 10x cell-called barcodes on the selected chromosomes
    peaks.bed                10x peaks on those chromosomes
    genes.gtf.gz             GENCODE v44 records on those chromosomes (v44 = 10x reference 2024-A)
    chrom.sizes              selected chromosomes only
    labels.tsv               barcode, Azimuth broad / coarse cell type (10x Genomics annotation)

The chromosomes carry the usual markers: MOBP, CX3CR1, P2RY12 (chr3), MBP, AQP4 (chr18), SLC17A7 (chr19).

Source: 10x Genomics, "10k Human Brain, Nuclei Isolated with Chromium Nuclei Isolation Kit, GEM-X Multiome ATAC + Gene
Expression", Cell Ranger ARC 2.2.0, GRCh38 (2024-A). Downloads about 500 MB (fragments ~400 MB, per-barcode
metrics 85 MB, GTF 50 MB, labels 20 MB).
"""
import argparse
import csv
import gzip
import io
import tarfile
import time
import urllib.request
from pathlib import Path

import pysam
from make_tutorial_data import HEADERS, lines

# GRCh38 lengths
CHROMS = {"chr3": 198295559, "chr18": 80373285, "chr19": 58617616}
BASE = "https://cf.10xgenomics.com/samples/cell-arc/2.2.0/10k_Human_Brain_MO_gemx/10k_Human_Brain_MO_gemx_"
GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz"
WINDOW = 10_000_000  # bp per remote tabix request


def fetch(url, tries=5):
    """Download a whole file; retry with backoff, since the EBI FTP host drops connections at times."""
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=120) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(10 * 2**attempt)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", default="tutorial_work/brain10k")
    out = Path(p.parse_args().out)
    out.mkdir(parents=True, exist_ok=True)

    cells = {r["barcode"] for r in csv.DictReader(lines(BASE + "per_barcode_metrics.csv")) if r["is_cell"] == "1"}

    # pysam would save the remote .tbi into the current directory unless a local index is given
    tbi = out / "remote.tbi"
    tbi.write_bytes(fetch(BASE + "atac_fragments.tsv.gz.tbi"))
    tbx = pysam.TabixFile(BASE + "atac_fragments.tsv.gz", index=str(tbi))
    raw = out / "fragments.tsv"
    with open(raw, "w") as f:
        for chrom, length in CHROMS.items():
            # whole-contig iteration over HTTP fails intermittently (htslib error -2): read 10 Mb windows, retry each
            for start in range(0, length, WINDOW):
                for attempt in range(5):
                    try:
                        # a fragment overlapping a window edge is returned twice; keep it only where its start falls
                        rows = [x for x in tbx.fetch(chrom, start, min(start + WINDOW, length))
                                if x.split("\t", 4)[3] in cells and start <= int(x.split("\t", 2)[1]) < start + WINDOW]
                        break
                    except (ValueError, OSError):
                        if attempt == 4:
                            raise
                f.writelines(x + "\n" for x in rows)
    tbi.unlink()
    pysam.tabix_index(str(raw), preset="bed", force=True)  # -> fragments.tsv.gz + .tbi, removes raw

    prefixes = tuple(c + "\t" for c in CHROMS)
    (out / "peaks.bed").write_text("".join(x for x in lines(BASE + "atac_peaks.bed") if x.startswith(prefixes)))
    gtf = fetch(GTF_URL)
    with open(out / "genes.gtf", "wb") as f:
        f.writelines(x for x in gzip.decompress(gtf).splitlines(True) if x.startswith((b"#",) + tuple(p.encode() for p in prefixes)))
    pysam.tabix_compress(str(out / "genes.gtf"), str(out / "genes.gtf.gz"), force=True)
    (out / "genes.gtf").unlink()
    (out / "chrom.sizes").write_text("".join(f"{c}\t{n}\n" for c, n in CHROMS.items()))

    with tarfile.open(fileobj=io.BytesIO(fetch(BASE + "cell_types.tar.gz"))) as tar:
        member = next(m for m in tar.getmembers() if m.name.endswith("Azimuth/cell_types.csv"))
        rows = csv.DictReader(io.TextIOWrapper(tar.extractfile(member)))
        with open(out / "labels.tsv", "w") as f:
            f.write("barcode\tbroad\tcoarse\n")
            f.writelines(f"{r['barcode']}\t{r['broad_cell_type']}\t{r['coarse_cell_type']}\n" for r in rows)

    print(f"{out}: {len(cells)} cell-called barcodes, chromosomes {', '.join(CHROMS)}")


if __name__ == "__main__":
    main()
