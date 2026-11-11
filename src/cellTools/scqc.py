"""scQC: Cell-level QC for scATAC-seq.

Runs the scQC-rs binary on the fragments file and appends its metrics to adata.obs of an AnnData Zarr store.
"""
import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata
import pandas as pd

from cellTools._bin import find_binary

METRICS = ["n_fragments", "mean_fragment_length", "median_fragment_length", "nucleosome_ratio"]


def _find():
    return find_binary("scQC-rs")

def main(argv=None):
    p = argparse.ArgumentParser(prog="scQC", description="Cell-level QC for scATAC-seq.")
    p.add_argument("-i", "--input", required=True, help="Input AnnData Zarr store")
    p.add_argument("-f", "--fragments", required=True, help="Fragments file (bgzip+tabix)")
    p.add_argument("-p", "--peaks", help="Peaks BED (for FRiP)")
    p.add_argument(
        "-t",
        "--tss",
        help="TSS file for TSS enrichment: GTF (.gtf/.gff, .gz ok) or BED (chrom, 0-based TSS, optional strand +/-)",
    )
    p.add_argument(
        "--tss-feature",
        choices=["gene", "transcript"],
        default="transcript",
        help="GTF record type used as TSS (default transcript = SnapATAC2). Ignored for BED",
    )
    p.add_argument("-n", "--threads", type=int, default=4, help="Threads (one contig per thread)")
    args = p.parse_args(argv)

    with tempfile.TemporaryDirectory() as tmp:
        tsv = Path(tmp) / "qc.tsv"
        cmd = [_find(), "-f", args.fragments, "-o", str(tsv), "--tss-feature", args.tss_feature, "-p", str(args.threads)]
        if args.peaks:
            cmd += ["--peaks", args.peaks]
        if args.tss:
            cmd += ["--tss", args.tss]
        r = subprocess.run(cmd, check=False)
        if r.returncode:
            sys.exit(r.returncode)
        qc = pd.read_csv(tsv, sep="\t", index_col="barcode")

    adata = anndata.read_zarr(args.input)
    qc = qc.reindex(adata.obs_names)
    for col in METRICS:
        adata.obs[col] = qc[col].fillna(0).astype(int if col == "n_fragments" else float)
    # FRiP / TSS_enrichment are 0.0 when the input file was not given
    for col in ("FRiP", "TSS_enrichment"):
        adata.obs[col] = qc[col].fillna(0.0) if col in qc else 0.0

    # write beside the input and swap in only after success, so a failed write keeps the original store
    src = Path(args.input)
    tmp_store = src.with_name(src.name + ".scqc-tmp")
    if tmp_store.exists():
        shutil.rmtree(tmp_store)
    adata.write_zarr(tmp_store)
    shutil.rmtree(src)
    tmp_store.rename(src)
    print(f"QC metrics appended to {args.input}")


if __name__ == "__main__":
    main()
