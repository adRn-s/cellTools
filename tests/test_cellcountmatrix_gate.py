"""Phase 2 gate (b): cellCountMatrix-atac output equals the independent ArchR-transcribed reference.

Runs on the real chr21 slice (DATA.md in the internal docs repo). Skipped when the binary or data are absent.
Build first: `cargo build --manifest-path rust/Cargo.toml`.
"""
import gzip
import subprocess
from pathlib import Path

import pytest
from reference_counts import reference_counts

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / ".venv/bin/cellCountMatrix-atac"
FRAG = ROOT / "data/pbmc_granulocyte_sorted_3k/chr21_cells.fragments.tsv.gz"
SIZES = ROOT / "data/reference/GRCh38.chrom.sizes"


pytestmark = pytest.mark.skipif(
    not (Path(str(BIN)).exists() and FRAG.exists() and SIZES.exists()), reason="binary or chr21 data missing"
)

def _run(tmp_path, *extra):
    out = tmp_path / "o.zarr"
    subprocess.run(
        [str(BIN), "-i", str(FRAG), "-o", str(out), "--chrom-sizes", str(SIZES), "-p", "2", *(() if "--standard" in extra else ("--standard", "archr")), *extra],
        check=True, capture_output=True,
    )
    return out

def _got(out):
    anndata = pytest.importorskip("anndata")
    a = anndata.read_zarr(out)
    coo, obs = a.X.tocoo(), a.obs_names.to_numpy()
    var = a.var_names.to_numpy()
    got = {}
    for i, j, v in zip(coo.row, coo.col, coo.data):
        c, r = var[j].split(":")
        got[(obs[i], c, int(r.split("-")[0]) // 500)] = int(v)
    return a, got







def _sizes():
    return [(n, int(sz)) for n, sz in (x.split("\t") for x in SIZES.read_text().splitlines())]


def test_counts_equal_reference(tmp_path):
    a, got = _got(_run(tmp_path))
    assert dict(reference_counts(FRAG, _sizes(), {"chr21"})) == got
    assert a.X.dtype.name == "uint32" and a.uns["binarized"] is False


def test_binarize_gives_ones_and_same_pattern(tmp_path):
    a, got = _got(_run(tmp_path, "--binarize"))
    ref = reference_counts(FRAG, _sizes(), {"chr21"})
    assert set(got) == set(ref) and set(got.values()) == {1}
    assert a.uns["binarized"] is True


def _got_feat(out):
    """(barcode, feature) -> count for peaks/TSS outputs."""
    anndata = pytest.importorskip("anndata")
    a = anndata.read_zarr(out)
    coo, obs, var = a.X.tocoo(), a.obs_names.to_numpy(), a.var_names.to_numpy()
    return a, {(obs[i], var[j]): int(v) for i, j, v in zip(coo.row, coo.col, coo.data)}




PEAKS = ROOT / "data/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_atac_peaks.bed"
_PBMC = ROOT / "data/pbmc_granulocyte_sorted_3k"
FULL_BAM = _PBMC / "pbmc_granulocyte_sorted_3k_atac_possorted_bam.bam"
FULL_FRAG = _PBMC / "pbmc_granulocyte_sorted_3k_atac_fragments.tsv.gz"
GTF = ROOT / "data/reference/gencode.v32.annotation.gtf.gz"


def _chr21_peaks(tmp_path):
    p = tmp_path / "chr21_peaks.bed"
    p.write_text("".join(ln for ln in PEAKS.read_text().splitlines(True) if ln.startswith("chr21\t")))
    return p


def test_peaks_equal_reference(tmp_path):
    from reference_counts import reference_peak_counts

    peaks = _chr21_peaks(tmp_path)
    out = _run(tmp_path, "--peaks", str(peaks))
    a, got = _got_feat(out)
    ref = reference_peak_counts(FRAG, _sizes(), {"chr21"}, peaks)
    assert dict(ref) == got
    assert a.uns["feature_set"] == "peaks" and "tile_size" not in a.uns
    assert a.X.dtype.name == "uint32"


def test_peaks_binarize(tmp_path):
    from reference_counts import reference_peak_counts

    peaks = _chr21_peaks(tmp_path)
    a, got = _got_feat(_run(tmp_path, "--peaks", str(peaks), "--binarize"))
    ref = reference_peak_counts(FRAG, _sizes(), {"chr21"}, peaks)
    assert set(got) == set(ref) and set(got.values()) == {1}
    assert a.uns["binarized"] is True


def test_tss_equal_reference(tmp_path):
    from reference_counts import reference_tss_counts

    a, got = _got_feat(_run(tmp_path, "--contigs", "chr21", "--tss", str(GTF), "--flank", "2000"))
    ref = reference_tss_counts(FRAG, _sizes(), {"chr21"}, GTF, flank=2000)
    assert dict(ref) == got
    assert a.uns["feature_set"] == "tss" and int(a.uns["flank"]) == 2000
    # var columns come straight from the GTF gene records, in column order
    assert list(a.var.columns) == ["gene_name", "chrom", "tss", "strand"]
    assert set(a.var["strand"]) <= {"+", "-"} and (a.var["chrom"] == "chr21").all()
    assert (a.var["tss"] >= 1).all() and a.var_names.is_unique
    gid = f'gene_id "{a.var_names[0]}"'
    with gzip.open(GTF, "rt") as fh:
        attrs = next(ln.split("\t")[8] for ln in fh if gid in ln and "\tgene\t" in ln)
    # gene_name is the attr after gene_id
    got_gn = next(a.split('"')[1] for a in attrs.split(";") if "gene_name" in a)
    assert got_gn == a.var.iloc[0]["gene_name"]


def test_tss_binarize(tmp_path):
    from reference_counts import reference_tss_counts

    _, got = _got_feat(_run(tmp_path, "--tss", str(GTF), "--binarize"))
    ref = reference_tss_counts(FRAG, _sizes(), {"chr21"}, GTF, flank=2000)
    assert set(got) == set(ref) and set(got.values()) == {1}


def test_tss_bed_equals_gtf(tmp_path):
    """A BED built from the GTF gene records (0-based TSS, strand, gene_id) gives the same matrix as the GTF."""
    bed = tmp_path / "genes.bed"
    with gzip.open(GTF, "rt") as fh, open(bed, "w") as out:
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if ln[0] == "#" or p[2] != "gene" or p[0] != "chr21":
                continue
            tss0 = int(p[3]) - 1 if p[6] == "+" else int(p[4]) - 1
            gid = p[8].split('gene_id "')[1].split('"')[0]
            out.write(f"chr21\t{tss0}\t{p[6]}\t{gid}\n")
    _, from_gtf = _got_feat(_run(tmp_path, "--contigs", "chr21", "--tss", str(GTF)))
    a, from_bed = _got_feat(_run(tmp_path, "--contigs", "chr21", "--tss", str(bed)))
    assert from_bed == from_gtf
    assert list(a.var.columns) == ["gene_name", "chrom", "tss", "strand"]

def test_tss_transcript_feature(tmp_path):
    """--tss-feature transcript: one column per transcript, named by transcript_id (unique)."""
    a, _ = _got_feat(_run(tmp_path, "--contigs", "chr21", "--tss", str(GTF), "--tss-feature", "transcript"))
    g, _ = _got_feat(_run(tmp_path, "--contigs", "chr21", "--tss", str(GTF)))
    assert a.var_names.is_unique and a.shape[1] > g.shape[1]
    assert a.var_names[0].startswith("ENST")

def test_feature_set_flags_conflict(tmp_path):
    peaks = _chr21_peaks(tmp_path)
    r = subprocess.run(
        [str(BIN), "-i", str(FRAG), "-o", str(tmp_path / "x.zarr"), "--chrom-sizes", str(SIZES),
         "--peaks", str(peaks), "--tss", str(GTF)],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode != 0 and "cannot be used with" in r.stderr
    r = subprocess.run(
        [str(BIN), "-i", str(FRAG), "-o", str(tmp_path / "x.zarr"), "--chrom-sizes", str(SIZES),
         "--bins", "500", "--peaks", str(peaks)],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode != 0 and "cannot be used with" in r.stderr


def _tiny_fragments(tmp_path, rows):
    """bgzip+tabix fragments file in tmp_path from (chrom, start0, end, barcode) rows."""
    pysam = pytest.importorskip("pysam")
    txt = tmp_path / "tiny.tsv"
    txt.write_text("".join(f"{c}\t{s}\t{e}\t{bc}\t1\n" for c, s, e, bc in sorted(rows)))
    gz = tmp_path / "tiny.tsv.gz"
    pysam.tabix_compress(str(txt), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="bed", force=True)
    return gz


def _tiny_sizes(tmp_path):
    p = tmp_path / "sizes.tsv"
    p.write_text("chr1\t100000\n")
    return p


def test_overlapping_peaks_both_count(tmp_path):
    # fragment 1000..1200 (0-based) -> insertions at 1001 and 1200 (1-based)
    frag = _tiny_fragments(tmp_path, [("chr1", 1000, 1200, "AAAC-1")])
    # peak A 0-based [1000,1100) -> 1-based 1001..1100: contains 1001 only
    # peak B 0-based [900,1300) -> 1-based 901..1300: contains both ends
    peaks = tmp_path / "p.bed"
    peaks.write_text("chr1\t1000\t1100\nchr1\t900\t1300\n")
    out = tmp_path / "o.zarr"
    cmd = [str(BIN), "-i", str(frag), "-o", str(out), "--chrom-sizes", str(_tiny_sizes(tmp_path)), "--peaks", str(peaks), "--min-frag-size", "1"]
    subprocess.run([*cmd, "--standard", "archr"], check=True, capture_output=True)
    _, got = _got_feat(out)
    assert got == {("AAAC-1", "chr1:1000-1100"): 1, ("AAAC-1", "chr1:900-1300"): 2}
    ref = dict(reference_peak_counts_tiny(frag, peaks))
    assert ref == got
    # SnapATAC2 paired-insertion: a fragment counts once for a peak holding both ends
    snap_out = tmp_path / "s.zarr"
    subprocess.run([*cmd[:4], str(snap_out), *cmd[5:], "--standard", "snapatac2"], check=True, capture_output=True)
    _, got = _got_feat(snap_out)
    assert got == {("AAAC-1", "chr1:1000-1100"): 1, ("AAAC-1", "chr1:900-1300"): 1}


def reference_peak_counts_tiny(frag, peaks):
    from reference_counts import reference_peak_counts

    return reference_peak_counts(frag, [("chr1", 100000)], {"chr1"}, peaks, min_frag=1)


def test_peak_on_unknown_contig_dropped_with_message(tmp_path):
    frag = _tiny_fragments(tmp_path, [("chr1", 1000, 1200, "AAAC-1")])
    peaks = tmp_path / "p.bed"
    peaks.write_text("chr1\t1000\t1100\nchrM\t10\t20\nchrUnk\t5\t9\n")
    out = tmp_path / "o.zarr"
    r = subprocess.run([str(BIN), "-i", str(frag), "-o", str(out), "--chrom-sizes", str(_tiny_sizes(tmp_path)),
                        "--peaks", str(peaks), "--min-frag-size", "1"], check=True, capture_output=True, text=True)
    assert "2 of 3 peaks dropped" in r.stderr
    a, _ = _got_feat(out)
    assert list(a.var_names) == ["chr1:1000-1100"]


def test_duplicate_peak_name_is_error(tmp_path):
    frag = _tiny_fragments(tmp_path, [("chr1", 1000, 1200, "AAAC-1")])
    peaks = tmp_path / "p.bed"
    peaks.write_text("chr1\t1000\t1100\nchr1\t1000\t1100\n")
    r = subprocess.run([str(BIN), "-i", str(frag), "-o", str(tmp_path / "o.zarr"),
                        "--chrom-sizes", str(_tiny_sizes(tmp_path)), "--peaks", str(peaks)],
                       capture_output=True, text=True, check=False)
    assert r.returncode != 0 and "duplicate peak name chr1:1000-1100" in r.stderr


# ---------------------------------------------------------------- BAM path

BAM = ROOT / "data/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_atac_possorted_bam.bam"
needs_bam = pytest.mark.skipif(
    not (BIN.exists() and BAM.exists() and Path(str(BAM) + ".bai").exists() and SIZES.exists()),
    reason="binary, BAM or .bai missing",
)


def _run_bam(tmp_path, bam, sizes_file, *extra):
    out = tmp_path / "b.zarr"
    r = subprocess.run(
        [str(BIN), "-i", str(bam), "-o", str(out), "--chrom-sizes", str(sizes_file), "--exclude-chr", "", "-p", "2", *(() if "--standard" in extra else ("--standard", "archr")), *extra],
        check=False, capture_output=True, text=True,
    )
    return r, out


def _synthetic_bam(tmp_path):
    """chr1 (10000 bp). Hand-derived expectation, see test_bam_offsets_and_filters_by_hand."""
    pysam = pytest.importorskip("pysam")
    bam = tmp_path / "s.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}]}

    def rec(fh, name, pos0, flag, tlen, cb, mapq=60):
        a = pysam.AlignedSegment(fh.header)
        a.query_name, a.query_sequence, a.flag = name, "ACGT" * 5, flag
        a.reference_id, a.reference_start, a.mapping_quality = 0, pos0, mapq
        a.cigarstring, a.template_length = "20M", tlen
        if cb:
            a.set_tag("CB", cb)
        fh.write(a)

    with pysam.AlignmentFile(str(bam), "wb", header=header) as fh:
        rec(fh, "p1", 999, 99, 300, "AAA")        # fwd proper mate, 1-based pos 1000
        rec(fh, "p2", 1100, 99, 300, "AAA", 10)   # same shape, low MAPQ
        rec(fh, "p1", 1279, 147, -300, "AAA")     # reverse mate of p1: must be ignored
        rec(fh, "p3", 2000, 1123, 300, "AAA")     # 0x400 duplicate (1123 = 99 | 1024)
        rec(fh, "p4", 3000, 97, 300, "AAA")       # paired, mate-mapped but NOT proper pair (97 = 0x61)
        rec(fh, "p5", 4000, 99, 300, None)        # no CB
        rec(fh, "p6", 5000, 99, 8, "AAA")         # end < start1 after offsets (8 - 1 - 5 + 4 ...): dropped
    pysam.index(str(bam))
    return bam


@needs_bam
def test_bam_offsets_and_filters_by_hand(tmp_path):
    pytest.importorskip("pysam")
    anndata = pytest.importorskip("anndata")
    bam = _synthetic_bam(tmp_path)
    sizes = tmp_path / "s.sizes"
    sizes.write_text("chr1\t10000\n")
    r, out = _run_bam(tmp_path, bam, sizes)
    assert r.returncode == 0, r.stderr

    def counts(path):
        a = anndata.read_zarr(path)
        coo, v = a.X.tocoo(), a.var_names.to_numpy()
        return {v[j]: int(x) for j, x in zip(coo.col, coo.data)}

    # p1: pos1=1000 -> start1=1004, end=1000+300-1-5=1294: tiles 2 and 2. p2: pos1=1101 -> 1105 / 1395: tiles 2,2.
    # p3 (dup): pos1=2001 -> 2005 / 2295: tiles 4,4. p6: pos1=5001 -> start1=5005, end=5001+8-1-5=5003 < start1: dropped.
    assert counts(out) == {"chr1:1000-1499": 4, "chr1:2000-2499": 2}

    r, out = _run_bam(tmp_path, bam, sizes, "--min-mapq", "30", "--drop-duplicates")
    assert counts(out) == {"chr1:1000-1499": 2}, "p2 (MAPQ 10) and p3 (duplicate) must go"


@needs_bam
def test_bam_chr21_equals_pysam_reference(tmp_path):
    anndata = pytest.importorskip("anndata")
    from reference_counts import reference_bam_counts

    sizes = tmp_path / "c.sizes"
    sizes.write_text("chr21\t46709983\n")
    for extra, kw in [((), {}), (("--min-mapq", "30", "--drop-duplicates"), {"min_mapq": 30, "drop_dup": True})]:
        r, out = _run_bam(tmp_path, BAM, sizes, *extra)
        assert r.returncode == 0, r.stderr
        a = anndata.read_zarr(out)
        coo, o, var = a.X.tocoo(), a.obs_names.to_numpy(), a.var_names.to_numpy()
        got = {}
        for i, j, x in zip(coo.row, coo.col, coo.data):
            c, rg = var[j].split(":")
            got[(o[i], c, int(rg.split("-")[0]) // 500)] = int(x)
        assert dict(reference_bam_counts(BAM, [("chr21", 46709983)], "chr21", **kw)) == got


def test_bam_flags_rejected_for_fragments_input(tmp_path):
    r = subprocess.run(
        [str(BIN), "-i", str(FRAG), "-o", str(tmp_path / "x.zarr"), "--chrom-sizes", str(SIZES), "--min-mapq", "30"],
        check=False, capture_output=True, text=True,
    )
    assert r.returncode != 0 and "only apply to BAM" in r.stderr


def test_contigs_restricts_var_axis(tmp_path):
    full_dir, sub_dir = tmp_path / "full", tmp_path / "sub"
    full_dir.mkdir()
    sub_dir.mkdir()
    full, _ = _got(_run(full_dir))
    sub, got = _got(_run(sub_dir, "--contigs", "chr21"))
    assert 0 < sub.n_vars < full.n_vars
    assert all(v.startswith("chr21:") for v in sub.var_names)
    assert dict(reference_counts(FRAG, _sizes(), {"chr21"})) == got


def test_contigs_matching_nothing_is_error(tmp_path):
    r = subprocess.run(
        [str(BIN), "-i", str(FRAG), "-o", str(tmp_path / "x.zarr"), "--chrom-sizes", str(SIZES), "--contigs", "chrNope"],
        check=False, capture_output=True, text=True,
    )
    assert r.returncode != 0 and "--contigs" in r.stderr


@pytest.mark.skipif(not FULL_BAM.exists(), reason="full PBMC BAM not available")
def test_full_bam_matches_fragments_peaks(tmp_path):
    """Full 7 GB BAM vs the 10x fragments file, peak matrix: per-cell sums agree."""
    import numpy as np
    anndata = pytest.importorskip("anndata")
    kw = ["--chrom-sizes", str(SIZES), "--peaks", str(PEAKS)]
    b, f = tmp_path / "b.zarr", tmp_path / "f.zarr"
    subprocess.run([str(BIN), "-i", str(FULL_BAM), "-o", str(b), *kw, "--drop-duplicates", "--min-mapq", "30"], check=True)
    subprocess.run([str(BIN), "-i", str(FULL_FRAG), "-o", str(f), *kw], check=True)
    ab, af = anndata.read_zarr(b), anndata.read_zarr(f)
    common = ab.obs_names.intersection(af.obs_names)
    assert len(common) > 0.99 * af.n_obs
    sb = np.asarray(ab[common].X.sum(1)).ravel()
    sf = np.asarray(af[common].X.sum(1)).ravel()
    assert np.corrcoef(sb, sf)[0, 1] > 0.999
    assert 0.99 < np.median(sb / np.maximum(sf, 1)) < 1.01


def test_snapatac2_tiles_match(tmp_path):
    """--standard snapatac2 vs `snap.pp.add_tile_matrix(paired-insertion, 500 bp)` on the chr21 slice.

    Gate: per-cell Pearson >= 0.99 and median ratio in [0.98, 1.02] on per-cell totals; the matrices should also be
    entry-for-entry identical (same tile index rule, same counting rule).
    """
    np = pytest.importorskip("numpy")
    snap = pytest.importorskip("snapatac2")
    ref = snap.pp.import_fragments(
        FRAG, chrom_sizes={"chr21": 46709983}, file=None, sorted_by_barcode=False, min_num_fragments=1
    )
    snap.pp.add_tile_matrix(ref, bin_size=500, counting_strategy="paired-insertion", exclude_chroms=None)
    R = ref.X[:].tocsr()

    out = _run(tmp_path, "--standard", "snapatac2", "--contigs", "chr21")
    anndata = pytest.importorskip("anndata")
    a = anndata.read_zarr(out)
    assert a.uns["standard"] == "snapatac2"
    pos = {b: i for i, b in enumerate(a.obs_names)}
    rows = [pos[b] for b in ref.obs_names if b in pos]
    assert len(rows) > 0.99 * R.shape[0]
    got_rows = a.X.tocsr()[rows]
    assert got_rows.shape[1] == R.shape[1]
    R = R[[i for i, b in enumerate(ref.obs_names) if b in pos]]
    x, y = np.asarray(got_rows.sum(1)).ravel(), np.asarray(R.sum(1)).ravel()
    assert np.corrcoef(x, y)[0, 1] >= 0.99
    assert 0.98 <= np.median(x / np.maximum(y, 1)) <= 1.02
    assert (got_rows != R).nnz == 0
