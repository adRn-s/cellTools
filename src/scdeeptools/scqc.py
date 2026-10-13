"""scQC: Cell-level QC for scATAC-seq.

Appends TSS enrichment, FRiP, fragment statistics to adata.obs.
"""
import argparse

import anndata

from scdeeptools import qc_logic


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
    args = p.parse_args(argv)

    # 1. Load Data
    adata = anndata.read_zarr(args.input)

    # 2. Compute Metrics using qc_logic
    # Fragment stats (always computed)
    frag_stats = qc_logic.compute_fragment_stats(args.fragments)

    # FRiP (if peaks provided)
    frip_scores = {}
    if args.peaks:
        frip_scores = qc_logic.compute_frip(args.fragments, args.peaks)

    # TSS enrichment (if TSS provided)
    tss_scores = {}
    if args.tss:
        tss_scores = qc_logic.compute_tss_enrichment(args.fragments, args.tss, record_type=args.tss_feature)

    # 3. Update adata.obs
    obs_names = adata.obs_names
    adata.obs["n_fragments"] = obs_names.map({k: v["n_fragments"] for k, v in frag_stats.items()}).fillna(0).astype(int)
    adata.obs["mean_fragment_length"] = obs_names.map({k: v["mean_fragment_length"] for k, v in frag_stats.items()}).fillna(0.0)
    adata.obs["median_fragment_length"] = obs_names.map({k: v["median_fragment_length"] for k, v in frag_stats.items()}).fillna(0.0)
    adata.obs["nucleosome_ratio"] = obs_names.map({k: v["nucleosome_ratio"] for k, v in frag_stats.items()}).fillna(0.0)

    # FRiP
    if frip_scores:
        adata.obs["FRiP"] = obs_names.map(frip_scores).fillna(0.0)
    else:
        adata.obs["FRiP"] = 0.0

    # TSS enrichment
    if tss_scores:
        adata.obs["TSS_enrichment"] = obs_names.map(tss_scores).fillna(0.0)
    else:
        adata.obs["TSS_enrichment"] = 0.0

    # 4. Save
    adata.write_zarr(args.input)
    print(f"QC metrics appended to {args.input}")


if __name__ == "__main__":
    main()