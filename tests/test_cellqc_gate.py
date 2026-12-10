"""Gate test for cellQC: validate on real PBMC 3k chr21 slice."""
import gzip
import os
import subprocess

import anndata
import pandas as pd
import pytest

from cellTools import cellqc_atac as cellqc

CHROM_SIZES = "data/reference/GRCh38.chrom.sizes"
FRAG = "data/pbmc_granulocyte_sorted_3k/chr21_cells.fragments.tsv.gz"
PEAKS = "data/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_atac_peaks.bed"
GTF = "data/reference/gencode.v32.annotation.gtf.gz"
REPO_ROOT = os.path.dirname(os.path.dirname(__file__))

needs_pbmc = pytest.mark.skipif(
    not all(os.path.exists(os.path.join(REPO_ROOT, p)) for p in (CHROM_SIZES, FRAG, PEAKS, GTF)),
    reason="PBMC 3k chr21 data missing (data/ is untracked)",
)


def _load_chrom_sizes_dict():
    d = {}
    with open(CHROM_SIZES) as f:
        for line in f:
            if line.strip():
                chrom, size = line.strip().split("\t")
                d[chrom] = int(size)
    return d


def _make_tss_bed(out_path):
    """SnapATAC2 TSS convention: GTF `transcript` records, 0-based start-1 (+) or end-1 (-), with strand."""
    with gzip.open(GTF, "rt") as f, open(out_path, "w") as out:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "transcript":
                continue
            tss = int(parts[3]) - 1 if parts[6] != "-" else int(parts[4]) - 1
            out.write(f"{parts[0]}\t{tss}\t{parts[6]}\n")


def _build_zarr(zarr_out):
    subprocess.run([
        ".venv/bin/cellCountMatrix-atac",
        "-i", FRAG,
        "-o", str(zarr_out),
        "--chrom-sizes", CHROM_SIZES,
        "--bins", "500",
        "-p", "4",
    ], check=True, cwd=REPO_ROOT)


@needs_pbmc
def test_cellqc_full_pipeline(tmp_path):
    """End-to-end: cellCountMatrix-atac -> cellQC -> verify obs columns and ranges."""
    zarr_out = tmp_path / "chr21.zarr"
    _build_zarr(zarr_out)

    tss_path = tmp_path / "tss.bed"
    _make_tss_bed(tss_path)

    cellqc.main([
        "-i", str(zarr_out),
        "-f", FRAG,
        "-t", str(tss_path),
        "-p", PEAKS,
        "--min-fragments", "0", "--min-tsse", "0",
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


@needs_pbmc
def test_cellqc_matches_snapatac2_fragments(tmp_path):
    """Compare n_fragments against SnapATAC2 import_fragments."""
    snap = pytest.importorskip("snapatac2")

    zarr_out = tmp_path / "chr21.zarr"
    _build_zarr(zarr_out)
    cellqc.main(["-i", str(zarr_out), "-f", FRAG, "--min-fragments", "0"])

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


def test_cellqc_smoke(tmp_path):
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

    cellqc.main(["-i", str(tmp_path / "test.zarr"), "-f", str(frag_raw) + ".gz", "--min-fragments", "0"])

    adata = anndata.read_zarr(tmp_path / "test.zarr")
    assert "TSS_enrichment" in adata.obs.columns
    assert "FRiP" in adata.obs.columns
    assert "n_fragments" in adata.obs.columns


def _write_frags(path, rows):
    import pysam

    raw = str(path)[:-3]
    with open(raw, "w") as f:
        f.writelines("\t".join(map(str, r)) + "\n" for r in sorted(rows))
    pysam.tabix_index(raw, preset="bed", force=True)  # writes <raw>.gz + .tbi


def _run_qc(frag, tmp_path, peaks=None, tss=None):
    """Run cellQC-rs on a fragments file; return {column: {barcode: value}}."""
    out = tmp_path / "qc.tsv"
    cmd = [cellqc._find(), "-f", str(frag), "-o", str(out), "--min-fragments", "0"]
    if peaks:
        cmd += ["--peaks", str(peaks)]
    if tss:
        cmd += ["--tss", str(tss), "--min-tsse", "0"]
    subprocess.run(cmd, check=True)
    return pd.read_csv(out, sep="\t", index_col="barcode").to_dict()


def test_frip_and_tss_match_brute_force(tmp_path):
    """Naive reference of the SnapATAC2 definitions: overlapping TSS windows, both strands, a TSS near 0, count > 1."""
    import random

    rng = random.Random(7)
    tss = [(500, "+"), (10_000, "+"), (11_500, "-"), (11_500, "+"), (11_500, "+"), (30_000, "-")]  # overlaps, one exact duplicate
    peaks = [(9_000, 9_500), (9_400, 9_800), (20_000, 20_300)]
    rows = []
    for bc in ("AAA-1", "CCC-1", "GGG-1"):
        for _ in range(2000):
            s = rng.randint(0, 33_000)
            rows.append(("chr1", s, s + rng.randint(30, 400), bc, rng.choice([1, 1, 2])))
    frag = tmp_path / "f.tsv.gz"
    _write_frags(frag, rows)
    tss_bed, peak_bed = tmp_path / "t.bed", tmp_path / "p.bed"
    tss_bed.write_text("".join(f"chr1\t{t}\t{s}\n" for t, s in tss))
    peak_bed.write_text("".join(f"chr1\t{a}\t{b}\n" for a, b in peaks))

    n_ins, in_peak = {}, {}
    prof = {bc: [0] * 4001 for bc in ("AAA-1", "CCC-1", "GGG-1")}
    for _c, s, e, bc, _n in rows:  # `count` column is ignored
        for pos in (s, e - 1):
            n_ins[bc] = n_ins.get(bc, 0) + 1
            in_peak[bc] = in_peak.get(bc, 0) + any(a <= pos < b for a, b in peaks)
            for t, strand in sorted(set(tss)):  # identical (pos, strand) entries count once
                lo = max(0, t - 2000)
                if lo <= pos < t + 2001:
                    idx = pos - lo if strand == "+" else (t + 2000) - pos
                    prof[bc][idx] += 1
    want_t = {}
    for bc, p in prof.items():
        centre = sum(p[1995:2006]) / 11
        want_t[bc] = centre / ((sum(p[:100]) + sum(p[-100:])) / 200 + 0.1)

    got_t = _run_qc(frag, tmp_path, tss=tss_bed)["TSS_enrichment"]
    got_p = _run_qc(frag, tmp_path, peaks=peak_bed)["FRiP"]
    assert set(got_t) == set(want_t) and set(got_p) == set(n_ins)
    for bc, want in want_t.items():
        assert got_t[bc] == pytest.approx(want, rel=1e-12)
        assert got_p[bc] == pytest.approx(in_peak[bc] / n_ins[bc], rel=1e-12)


def _snap_chr21():
    snap = pytest.importorskip("snapatac2")
    return snap, snap.pp.import_fragments(
        FRAG, chrom_sizes={"chr21": 46709983}, file=None, sorted_by_barcode=False, min_num_fragments=1
    )


def _assert_matches(mine, ref_series):
    np = pytest.importorskip("numpy")
    common = [b for b in ref_series.index if b in mine]
    assert len(common) > 0.99 * len(ref_series)
    x, y = np.array([mine[b] for b in common]), ref_series[common].to_numpy()
    assert np.corrcoef(x, y)[0, 1] >= 0.99
    assert 0.98 <= np.median(x / np.maximum(y, 1e-9)) <= 1.02


@needs_pbmc
def test_frip_matches_snapatac2(tmp_path):
    """FRiP vs SnapATAC2 `frip(count_as_insertion=True)` on the chr21 slice."""
    snap, a = _snap_chr21()
    snap.metrics.frip(a, {"f": PEAKS}, count_as_insertion=True)
    _assert_matches(_run_qc(FRAG, tmp_path, peaks=PEAKS)["FRiP"], pd.Series(dict(zip(a.obs_names, a.obs["f"]))))


@needs_pbmc
def test_tss_enrichment_matches_snapatac2(tmp_path):
    """TSS enrichment vs SnapATAC2 `tsse` (same GTF) on the chr21 slice."""
    snap, a = _snap_chr21()
    snap.metrics.tsse(a, GTF)
    tss_path = tmp_path / "tss.bed"
    _make_tss_bed(tss_path)
    from_gtf = _run_qc(FRAG, tmp_path, tss=GTF)["TSS_enrichment"]  # GTF straight from the user, default record type = transcript
    _assert_matches(from_gtf, pd.Series(dict(zip(a.obs_names, a.obs["tsse"]))))
    from_bed = _run_qc(FRAG, tmp_path, tss=tss_path)["TSS_enrichment"]
    assert from_bed == pytest.approx(from_gtf, rel=1e-12)
