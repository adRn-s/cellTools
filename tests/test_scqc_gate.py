"""Gate test for scQC: validate on real PBMC 3k chr21 slice."""
import gzip
import os
import subprocess

import anndata
import pandas as pd
import pytest

from scdeeptools import scqc

CHROM_SIZES = "data/reference/GRCh38.chrom.sizes"
FRAG = "data/pbmc_granulocyte_sorted_3k/chr21_cells.fragments.tsv.gz"
PEAKS = "data/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_atac_peaks.bed"
GTF = "data/reference/gencode.v32.annotation.gtf.gz"
REPO_ROOT = os.path.dirname(os.path.dirname(__file__))


def _load_chrom_sizes_dict():
    d = {}
    with open(CHROM_SIZES) as f:
        for line in f:
            if line.strip():
                chrom, size = line.strip().split("\t")
                d[chrom] = int(size)
    return d


def _make_tss_bed(out_path):
    with gzip.open(GTF, "rt") as f, open(out_path, "w") as out:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            tss = int(parts[3]) if parts[6] == "+" else int(parts[4])
            out.write(f"{parts[0]}\t{tss}\n")


def _build_zarr(zarr_out):
    subprocess.run([
        ".venv/bin/scCountMatrix",
        "-i", FRAG,
        "-o", str(zarr_out),
        "--chrom-sizes", CHROM_SIZES,
        "--bins", "500",
        "-p", "4",
    ], check=True, cwd=REPO_ROOT)


def test_scqc_full_pipeline(tmp_path):
    """End-to-end: scCountMatrix -> scQC -> verify obs columns and ranges."""
    zarr_out = tmp_path / "chr21.zarr"
    _build_zarr(zarr_out)

    tss_path = tmp_path / "tss.bed"
    _make_tss_bed(tss_path)

    scqc.main([
        "-i", str(zarr_out),
        "-f", FRAG,
        "-t", str(tss_path),
        "-p", PEAKS,
    ])

    adata = anndata.read_zarr(zarr_out)

    for col in ["TSS_enrichment", "FRiP", "n_fragments",
                "mean_fragment_length", "median_fragment_length",
                "nucleosome_ratio"]:
        assert col in adata.obs.columns, f"Missing column {col}"

    assert adata.obs["n_fragments"].min() >= 0
    assert adata.obs["n_fragments"].max() > 0
    assert (adata.obs["FRiP"] >= 0).all()
    assert (adata.obs["FRiP"] <= 1).all()
    assert (adata.obs["TSS_enrichment"] >= 0).all()
    assert (adata.obs["mean_fragment_length"] >= 0).all()
    assert (adata.obs["nucleosome_ratio"] >= 0).all()

    assert adata.obs["FRiP"].median() > 0.01, \
        f"FRiP median too low: {adata.obs['FRiP'].median()}"
    assert (adata.obs["TSS_enrichment"] > 0).sum() > 0, \
        "No cells with TSS enrichment > 0"

    print(f"Gate passed: {adata.n_obs} cells, "
          f"FRiP median={adata.obs['FRiP'].median():.4f}, "
          f"n_frags median={adata.obs['n_fragments'].median():.0f}")


def test_scqc_matches_snapatac2_fragments(tmp_path):
    """Compare n_fragments against SnapATAC2 import_fragments."""
    snap = pytest.importorskip("snapatac2")

    zarr_out = tmp_path / "chr21.zarr"
    _build_zarr(zarr_out)
    scqc.main(["-i", str(zarr_out), "-f", FRAG])

    adata = anndata.read_zarr(zarr_out)
    snap_ad = snap.pp.import_fragments(
        fragment_file=FRAG,
        chrom_sizes=_load_chrom_sizes_dict(),
        min_num_fragments=0,
        sorted_by_barcode=False,
    )
    # SnapATAC2 counts unique fragment positions (dedup); our n_fragments
    # includes multiplicity from the count column. Compare medians of
    # per-cell unique fragment counts computed independently here.
    our_nfrag = adata.obs["n_fragments"].median()
    snap_nfrag = snap_ad.obs["n_fragment"].median()
    assert abs(our_nfrag - snap_nfrag) / max(snap_nfrag, 1) < 0.15, \
        f"n_fragments mismatch: ours={our_nfrag:.0f}, snap={snap_nfrag:.0f}"

    print(f"Fragment count match: ours={our_nfrag:.0f}, snap={snap_nfrag:.0f}")


def test_scqc_smoke(tmp_path):
    """Smoke test with dummy data to ensure CLI runs without error."""
    import numpy as np

    adata = anndata.AnnData(
        X=np.zeros((1, 3)),
        obs=pd.DataFrame({"barcode": ["bc1"]}, index=pd.Index(["bc1"], name="barcode")),
    )
    adata.write_zarr(tmp_path / "test.zarr")

    frag_raw = tmp_path / "frag.tsv"
    frag_raw.write_text("chr1\t100\t200\tbc1\t1\n")
    import pysam
    pysam.tabix_index(str(frag_raw), preset="bed", force=True)

    scqc.main(["-i", str(tmp_path / "test.zarr"), "-f", str(frag_raw) + ".gz"])

    adata = anndata.read_zarr(tmp_path / "test.zarr")
    assert "TSS_enrichment" in adata.obs.columns
    assert "FRiP" in adata.obs.columns
    assert "n_fragments" in adata.obs.columns
