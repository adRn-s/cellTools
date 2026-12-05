"""Fetch the chr21 slice of the 10x PBMC 3k Multiome dataset used by the tutorial.

Nothing is re-hosted: every file comes from 10x Genomics or GENCODE. The fragments file (467 MB) is NOT
downloaded in full; only the chr21 records are read through tabix range requests.

    python make_tutorial_data.py [--out tutorial_work/pbmc3k_chr21]

Output directory:

    fragments.tsv.gz(.tbi)   chr21 fragments of the 10x cell-called barcodes + low-count barcodes
    peaks.bed                10x peaks on chr21
    genes.gtf.gz             GENCODE v32 records on chr21
    chrom.sizes              chr21 only
    cell_calls.tsv           barcode<TAB>is_cell (10x call), for comparing against cellQC filtering

Source: 10x Genomics, "PBMC from a healthy donor, granulocytes removed through cell sorting (3k)",
Cell Ranger ARC 2.0.0, GRCh38. Downloads ~125 MB in total (per_barcode_metrics.csv 78 MB, GTF 43 MB).
"""
import argparse
import collections
import csv
import gzip
import io
import time
import urllib.request
from pathlib import Path

import pysam

CHROM = "chr21"
CHROM_LEN = 46709983
MIN_FRAGS_NONCELL = 5  # keep non-cell barcodes with at least this many chr21 fragments (else ~2.4M ambient barcodes)
BASE = "https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_"
GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.annotation.gtf.gz"


# cf.10xgenomics.com answers HTTP 403 to the default Python-urllib User-Agent; shared by all tutorial downloads
HEADERS = {"User-Agent": "cellTools-tutorial"}


def fetch(url, tries=5):
    """Whole-file download with retry and backoff; 10x and EBI both drop connections at times."""
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=120) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(10 * 2**attempt)


def lines(url):
    """Stream a (possibly gzipped) text file from a URL, using fetch()."""
    data = fetch(url)
    if url.endswith(".gz"):
        with gzip.open(io.BytesIO(data), "rt") as f:
            yield from f
    else:
        yield from (x.decode() for x in data.splitlines(keepends=True))


def fetch_to(url, path, tries=5):
    """Stream a large file to `path` (1 MiB chunks via `path.part`), same retry loop as fetch()."""
    path = Path(path)
    part = path.with_name(path.name + ".part")
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=120) as r, open(part, "wb") as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            part.rename(path)
            return
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", default="tutorial_work/pbmc3k_chr21")
    out = Path(p.parse_args().out)
    out.mkdir(parents=True, exist_ok=True)

    is_cell = {r["barcode"]: int(r["is_cell"]) for r in csv.DictReader(lines(BASE + "per_barcode_metrics.csv"))}
    # pysam saves the remote .tbi into the current directory unless a local index is given
    tbi = out / "remote.tbi"
    tbi.write_bytes(fetch(BASE + "atac_fragments.tsv.gz.tbi"))
    frags = list(pysam.TabixFile(BASE + "atac_fragments.tsv.gz", index=str(tbi)).fetch(CHROM))
    tbi.unlink()
    counts = collections.Counter(line.split("\t", 4)[3] for line in frags)
    keep = {b for b, n in counts.items() if is_cell.get(b, 0) == 1 or n >= MIN_FRAGS_NONCELL}

    raw = out / "fragments.tsv"
    raw.write_text("".join(line + "\n" for line in frags if line.split("\t", 4)[3] in keep))
    pysam.tabix_index(str(raw), preset="bed", force=True)  # -> fragments.tsv.gz + .tbi, removes raw
    (out / "peaks.bed").write_text("".join(x for x in lines(BASE + "atac_peaks.bed") if x.startswith(CHROM + "\t")))
    with gzip.open(out / "genes.gtf.gz", "wt") as f:
        f.writelines(x for x in lines(GTF_URL) if x.startswith(("#", CHROM + "\t")))
    (out / "chrom.sizes").write_text(f"{CHROM}\t{CHROM_LEN}\n")
    (out / "cell_calls.tsv").write_text("".join(f"{b}\t{is_cell.get(b, 0)}\n" for b in sorted(keep)))

    n_cells = sum(is_cell.get(b, 0) for b in keep)
    print(f"{out}: {len(keep)} barcodes ({n_cells} cell-called, {len(keep) - n_cells} other)")


if __name__ == "__main__":
    main()
