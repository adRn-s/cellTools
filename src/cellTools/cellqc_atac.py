"""cellQC-atac: cell-level QC and pass/fail gate for scATAC-seq.

Runs the cellQC-atac-rs binary on the fragments file for the cells of an AnnData Zarr store, then appends its
metrics and ``obs/pass_qc`` (the gate ``cellSpectral-atac`` reads) to adata.obs. Exit code 2 means no cell passes
(the store is still updated).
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
    return find_binary("cellQC-atac-rs")


def _plot(qc, path):
    """Three panels on the rows `qc` (one per store cell): what the gates cut and where the fragment counts sit."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    qc = qc[qc["n_fragments"].fillna(0) > 0]
    if qc.empty:
        print("no barcode has fragments: diagnostic plot not written")
        return
    n = qc["n_fragments"].to_numpy(float)
    ok = qc["pass_qc"].fillna(False).to_numpy(bool)
    has_tss = "TSS_enrichment" in qc
    fig, axes = plt.subplots(1, 3 if has_tss else 2, figsize=(5 * (3 if has_tss else 2), 4), constrained_layout=True)
    colors = {True: "#0072B2", False: "#D55E00"}

    ax = axes[0]
    rank = np.argsort(np.argsort(-n)) + 1
    for flag, label in ((False, "fail"), (True, "pass")):
        m = ok == flag
        ax.scatter(rank[m], n[m], s=3, c=colors[flag], label=f"{label} ({m.sum()})", linewidths=0)
    ax.set(xscale="log", yscale="log", xlabel="barcode rank", ylabel="n_fragments", title="Barcode rank")
    ax.legend(markerscale=4)

    ax = axes[1]
    bins = np.linspace(np.log10(n.min()), np.log10(n.max()) + 1e-9, 60)
    ax.hist([np.log10(n[ok]), np.log10(n[~ok])], bins=bins, stacked=True, color=[colors[True], colors[False]], label=["pass", "fail"])
    ax.set(xlabel="log10 n_fragments", ylabel="cells", title="Fragments per cell")
    ax.legend()

    if has_tss:
        ax = axes[2]
        t = qc["TSS_enrichment"].to_numpy(float)
        for flag in (False, True):
            m = ok == flag
            ax.scatter(np.log10(n[m]), t[m], s=3, c=colors[flag], linewidths=0)
        ax.set(xlabel="log10 n_fragments", ylabel="TSS enrichment", title="TSS enrichment vs fragments")
    fig.savefig(path, dpi=130)
    plt.close(fig)
    print(f"diagnostic plot written to {path}")


def main(argv=None):
    p = argparse.ArgumentParser(prog="cellQC-atac", description="Cell-level QC and pass/fail gate for scATAC-seq.")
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
    p.add_argument(
        "--min-fragments",
        default="1000",
        help="Gate: n_fragments >= this (a number, 'auto' = MAD lower bound over the store's cells, or 'droplet' = "
        "barcode-rank knee, only meaningful when the store still holds empty droplets; default 1000)",
    )
    p.add_argument(
        "--min-tsse",
        help="Gate: TSS_enrichment >= this (a number or 'auto'; default 5). Needs --tss; without --tss the TSS gate is off",
    )
    p.add_argument("--table", help="Also keep the metrics and pass_qc as a TSV (the store always gets them in obs)")
    p.add_argument(
        "--plot",
        help="Write a diagnostic PNG: barcode-rank curve, n_fragments histogram and (with --tss) TSS enrichment vs "
        "n_fragments, cells coloured by pass_qc. Needs matplotlib (pip install 'cellTools[plot]')",
    )
    p.add_argument("-n", "--threads", type=int, default=16, help="Threads (one contig per thread)")
    p.add_argument("-v", action="count", default=0, help="More stderr: -v adds checkpoints and stage times, -vv adds all progress details (stdout and files are unchanged)")
    args = p.parse_args(argv)

    adata = anndata.read_zarr(args.input)
    with tempfile.TemporaryDirectory() as tmp:
        tsv = Path(tmp) / "qc.tsv"
        barcodes = Path(tmp) / "barcodes.txt"
        barcodes.write_text("\n".join(map(str, adata.obs_names)) + "\n")
        cmd = [
            _find(), "-f", args.fragments, "-o", str(tsv), "--tss-feature", args.tss_feature,
            "-p", str(args.threads), "--barcodes", str(barcodes), "--min-fragments", args.min_fragments, *["-v"] * args.v,
        ]
        if args.peaks:
            cmd += ["--peaks", args.peaks]
        if args.tss:
            cmd += ["--tss", args.tss]
        if args.min_tsse:
            cmd += ["--min-tsse", args.min_tsse]
        r = subprocess.run(cmd, check=False)
        if r.returncode not in (0, 2):  # 2 = no cell passes; the table is still written
            sys.exit(r.returncode)
        qc = pd.read_csv(tsv, sep="\t", index_col="barcode")
        if args.table:
            shutil.copyfile(tsv, args.table)
        src = Path(args.input)
        shutil.copyfile(tsv.with_name("qc.tsv.cellQC-atac.decisions.json"),
                        src.with_name(src.name.removesuffix(".zarr") + ".cellQC-atac.decisions.json"))

    qc = qc.reindex(adata.obs_names)
    for col in METRICS:
        adata.obs[col] = qc[col].fillna(0).astype(int if col == "n_fragments" else float)
    # FRiP / TSS_enrichment are 0.0 when the input file was not given
    for col in ("FRiP", "TSS_enrichment"):
        adata.obs[col] = qc[col].fillna(0.0) if col in qc else 0.0
    adata.obs["pass_qc"] = qc["pass_qc"].fillna(False).astype(bool)

    # write beside the input and swap in only after success, so a failed write keeps the original store
    src = Path(args.input)
    tmp_store = src.with_name(src.name + ".cellqc-tmp")
    if tmp_store.exists():
        shutil.rmtree(tmp_store)
    adata.write_zarr(tmp_store)
    shutil.rmtree(src)
    tmp_store.rename(src)
    print(f"QC metrics and pass_qc appended to {args.input} ({int(adata.obs['pass_qc'].sum())} of {adata.n_obs} cells pass)")
    if args.plot:
        _plot(qc, args.plot)
    if r.returncode == 2:
        sys.exit(2)


if __name__ == "__main__":
    main()
