"""Fetch the whole-genome 10x GEM-X Multiome "10k Human Brain" files used by brain10k_multiome.ipynb.

Nothing is re-hosted: files come from 10x Genomics, GENCODE and UCSC. Downloads about 3.6 GB
(fragments 2.9 GB, GEX matrix 158 MB, cell_types 20 MB, GTF 50 MB). Files that already exist are skipped.

    python make_brain10k_data.py [--out data/brain10k]

Output directory:

    10k_Human_Brain_MO_gemx_filtered_feature_bc_matrix.h5   GEX counts of the 10x cell-called barcodes
    10k_Human_Brain_MO_gemx_atac_fragments.tsv.gz(.tbi)     whole-genome fragments
    10k_Human_Brain_MO_gemx_atac_peaks.bed                  10x peaks
    extracted/cell_types/Azimuth/cell_types.csv             Azimuth labels (10x Genomics annotation)
    reference/gencode.v50.primary_assembly.annotation.gtf.gz                 GENCODE v50 (matches sc10k reference run; 10x reference 2024-A is v44 but sc10k rerun used v50)
    reference/GRCh38.chrom.sizes                            hg38 primary contig lengths (chr1-22, X, Y, M)

Source: 10x Genomics, "10k Human Brain, Nuclei Isolated with Chromium Nuclei Isolation Kit, GEM-X Multiome ATAC + Gene
Expression", Cell Ranger ARC 2.2.0, GRCh38 (2024-A).
"""
import argparse
import re
import tarfile
from pathlib import Path

from make_tutorial_data import fetch_to

PFX = "10k_Human_Brain_MO_gemx_"
BASE = "https://cf.10xgenomics.com/samples/cell-arc/2.2.0/10k_Human_Brain_MO_gemx/" + PFX
GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.primary_assembly.annotation.gtf.gz"
SIZES_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes"
TENX = ["filtered_feature_bc_matrix.h5", "atac_fragments.tsv.gz", "atac_fragments.tsv.gz.tbi", "atac_peaks.bed",
        "cell_types.tar.gz"]


def get(url, path):
    if path.exists():
        print("have", path)
        return
    print("fetch", url)
    path.parent.mkdir(parents=True, exist_ok=True)
    fetch_to(url, path)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", default="data/brain10k")
    out = Path(p.parse_args().out)
    for name in TENX:
        get(BASE + name, out / (PFX + name))
    az = out / "extracted" / "cell_types" / "Azimuth" / "cell_types.csv"
    if not az.exists():
        with tarfile.open(out / (PFX + "cell_types.tar.gz")) as t:
            t.extractall(out / "extracted", filter="data")
    get(GTF_URL, out / "reference" / "gencode.v50.primary_assembly.annotation.gtf.gz")
    sizes = out / "reference" / "GRCh38.chrom.sizes"
    if not sizes.exists():
        tmp = out / "reference" / "hg38.chrom.sizes"
        get(SIZES_URL, tmp)
        keep = [ln for ln in tmp.read_text().splitlines(True) if re.fullmatch(r"chr(\d+|X|Y|M)", ln.split()[0])]
        sizes.write_text("".join(keep))
        tmp.unlink()


if __name__ == "__main__":
    main()
