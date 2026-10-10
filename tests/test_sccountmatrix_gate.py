"""Phase 2 gate (b): scCountMatrix output equals the independent ArchR-transcribed reference.

Runs on the real chr21 slice (docs/DATA.md). Skipped when the binary or data are absent.
Build first: `cargo build --manifest-path rust/Cargo.toml`.
"""
import subprocess
from pathlib import Path

import pytest
from reference_counts import reference_counts

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "rust/target/debug/scCountMatrix"
FRAG = ROOT / "data/pbmc_granulocyte_sorted_3k/chr21_cells.fragments.tsv.gz"
SIZES = ROOT / "data/reference/GRCh38.chrom.sizes"

pytestmark = pytest.mark.skipif(
    not (BIN.exists() and FRAG.exists() and SIZES.exists()), reason="binary or chr21 data missing"
)


def _run(tmp_path, *extra):
    out = tmp_path / "o.zarr"
    subprocess.run(
        [str(BIN), "-i", str(FRAG), "-o", str(out), "--chrom-sizes", str(SIZES), "-p", "2", *extra],
        check=True, capture_output=True,
    )
    return out


def _got(out):
    anndata = pytest.importorskip("anndata")
    a = anndata.read_zarr(out)
    coo, obs, var = a.X.tocoo(), a.obs_names.to_numpy(), a.var_names.to_numpy()
    got = {}
    for i, j, v in zip(coo.row, coo.col, coo.data):
        c, r = var[j].split(":")
        got[(obs[i], c, int(r.split("-")[0]) // 500)] = int(v)
    return a, got


def _sizes():
    return [(n, int(l)) for n, l in (x.split("\t") for x in SIZES.read_text().splitlines())]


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
GTF = ROOT / "data/reference/gencode.v32.annotation.gtf.gz"


def _chr21_peaks(tmp_path):
    p = tmp_path / "chr21_peaks.bed"
    p.write_text("".join(l for l in PEAKS.read_text().splitlines(True) if l.startswith("chr21\t")))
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

    a, got = _got_feat(_run(tmp_path, "--tss", str(GTF), "--flank", "2000"))
    ref = reference_tss_counts(FRAG, _sizes(), {"chr21"}, GTF, flank=2000)
    assert dict(ref) == got
    assert a.uns["feature_set"] == "tss" and int(a.uns["flank"]) == 2000


def test_tss_binarize(tmp_path):
    from reference_counts import reference_tss_counts

    _, got = _got_feat(_run(tmp_path, "--tss", str(GTF), "--binarize"))
    ref = reference_tss_counts(FRAG, _sizes(), {"chr21"}, GTF, flank=2000)
    assert set(got) == set(ref) and set(got.values()) == {1}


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
    subprocess.run([str(BIN), "-i", str(frag), "-o", str(out), "--chrom-sizes", str(_tiny_sizes(tmp_path)),
                    "--peaks", str(peaks), "--min-frag-size", "1"], check=True, capture_output=True)
    _, got = _got_feat(out)
    assert got == {("AAAC-1", "chr1:1000-1100"): 1, ("AAAC-1", "chr1:900-1300"): 2}
    ref = dict(reference_peak_counts_tiny(frag, peaks))
    assert ref == got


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
    assert "2 peaks dropped" in r.stderr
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
