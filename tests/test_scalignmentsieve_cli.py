"""scAlignmentSieve-rs end to end on a tiny pysam-built BAM.

Window and shift expectations follow the fragment_window unit tests in
rust/src/alignment_sieve.rs and the hp apply_shift rules.
"""
import shutil
import subprocess
from pathlib import Path

import pysam
import pytest

ROOT = Path(__file__).resolve().parents[1]
HEADER = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}]}
READ_LEN = 50
SEQ = "ACGT" * (READ_LEN // 4) + "AC"


def _bin():
    exe = ROOT / "rust" / "target" / "release" / "scAlignmentSieve-rs"
    if not exe.exists():
        exe2 = shutil.which("scAlignmentSieve-rs")
        if exe2 is None:
            pytest.skip("scAlignmentSieve-rs not built (cargo build --release --manifest-path rust/Cargo.toml)")
        return exe2
    return str(exe)


def _seg(name, pos, flag, *, tlen=0, mpos=-1, mapq=60, cb="AAA"):
    s = pysam.AlignedSegment()
    s.query_name = name
    s.query_sequence = SEQ
    s.query_qualities = pysam.qualitystring_to_array("I" * READ_LEN)
    s.reference_id = 0
    s.reference_start = pos
    s.cigarstring = f"{READ_LEN}M"
    s.flag = flag
    s.mapping_quality = mapq
    s.template_length = tlen
    s.next_reference_id = 0 if mpos >= 0 else -1
    s.next_reference_start = mpos
    if cb is not None:
        s.set_tag("CB", cb)
    return s


def _write_bam(path, recs):
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as f:
        for r in recs:
            f.write(r)
    return path


def _run(inp, out, *args):
    return subprocess.run(
        [_bin(), "-i", str(inp), "-o", str(out), *args], capture_output=True, text=True, check=False
    )


def _records(path):
    with pysam.AlignmentFile(str(path)) as f:
        return [
            (r.query_name, r.reference_start, r.cigarstring,
             r.get_tag("CB") if r.has_tag("CB") else None,
             r.query_sequence, r.query_qualities.tolist())
            for r in f
        ]


def _by_name(path):
    return {r[0]: r for r in _records(path)}


@pytest.fixture
def bam(tmp_path):
    recs = [
        _seg("se_f", 1000, 0),                                # single-end forward
        _seg("se_r", 1000, 16),                               # single-end reverse
        _seg("pe1", 1000, 99, tlen=300, mpos=1250),           # proper pair, read1 forward
        _seg("pe2", 1250, 147, tlen=-300, mpos=1000),         # proper pair, read2 reverse
        _seg("other_bc", 2000, 0, cb="BBB"),
        _seg("no_cb", 3000, 0, cb=None),
        _seg("lowq", 4000, 0, mapq=5),
        _seg("dup", 5000, 1024),                              # 0x400 duplicate, single-end
    ]
    return _write_bam(tmp_path / "in.bam", recs)


def test_identity_keeps_all_records_and_payload(bam, tmp_path):
    out = tmp_path / "out.bam"
    r = _run(bam, out)
    assert r.returncode == 0, r.stderr
    got = _by_name(out)
    assert set(got) == {"se_f", "se_r", "pe1", "pe2", "other_bc", "no_cb", "lowq", "dup"}
    assert got["se_f"][1] == 1000 and got["se_f"][2] == "50M"
    assert got["se_f"][3] == "AAA"  # CB preserved
    assert got["se_f"][4] == SEQ  # SEQ unchanged
    assert got["se_f"][5] == [40] * READ_LEN  # 'I' = Q40, QUAL unchanged


def test_extend_reads_len_places_window_start(bam, tmp_path):
    # SE forward starts at pos; SE reverse ends at alignment end (fragment_window rules).
    out = tmp_path / "ext.bam"
    r = _run(bam, out, "--extend-reads-len", "200")
    assert r.returncode == 0, r.stderr
    got = _by_name(out)
    assert got["se_f"][1] == 1000
    assert got["se_r"][1] == 1050 - 200  # window (850, 1050) starts at 850
    assert got["se_f"][2] == "50M"  # CIGAR rewritten to M=read_len


def test_center_reads_centers_window_on_read(bam, tmp_path):
    # window (1000,1100) centre 1050, minus half read length 25 -> 1025; reverse (950,1050) -> 975.
    out = tmp_path / "ctr.bam"
    r = _run(bam, out, "--center-reads", "--extend-reads-len", "100")
    assert r.returncode == 0, r.stderr
    got = _by_name(out)
    assert got["se_f"][1] == 1025
    assert got["se_r"][1] == 975


def test_offset_shifts_read1_forward_and_drops_left_extension(bam, tmp_path):
    out = tmp_path / "shift.bam"
    r = _run(bam, out, "--offset", "4,-5")
    assert r.returncode == 0, r.stderr
    assert "dropped 1 reads" in r.stderr
    got = _by_name(out)
    assert "pe2" not in got  # read2 reverse would extend past its original span
    assert got["pe1"][1] == 1004  # + plus offset
    assert got["pe1"][2] == "4S46M"  # leading bases trimmed from CIGAR
    assert got["pe1"][4] == SEQ  # SEQ untouched by the shift
    assert got["pe1"][3] == "AAA"


def test_barcode_whitelist_keeps_listed_cells_only(bam, tmp_path):
    wl = tmp_path / "barcodes.txt"
    wl.write_text("AAA\n")
    out = tmp_path / "bc.bam"
    r = _run(bam, out, "--barcodes", str(wl))
    assert r.returncode == 0, r.stderr
    got = _by_name(out)
    assert "other_bc" not in got  # CB not in whitelist
    assert "no_cb" not in got  # no CB tag at all is dropped when a whitelist is given
    assert {"se_f", "se_r", "pe1", "pe2"} <= set(got)
    assert "Filtered: " in r.stderr


def test_min_mapq_and_duplicate_flag_filter(bam, tmp_path):
    out = tmp_path / "filt.bam"
    r = _run(bam, out, "--min-mapq", "30", "--sam-flag-exclude", "1024")
    assert r.returncode == 0, r.stderr
    got = _by_name(out)
    assert "lowq" not in got
    assert "dup" not in got
    assert "se_f" in got


def test_deterministic_output(bam, tmp_path):
    a = tmp_path / "a.bam"
    b = tmp_path / "b.bam"
    args = ["--extend-reads-len", "200", "--offset", "4,-5"]
    assert _run(bam, a, *args).returncode == 0
    assert _run(bam, b, *args).returncode == 0
    assert _records(a) == _records(b)


@pytest.mark.xfail(
    strict=True,
    reason="BUG: extension rewrites POS without re-sorting, yet header keeps SO:coordinate",
)
def test_extended_output_is_coordinate_sorted(bam, tmp_path):
    out = tmp_path / "sorted.bam"
    assert _run(bam, out, "--extend-reads-len", "200").returncode == 0
    positions = [r[1] for r in _records(out)]
    assert positions == sorted(positions)


def test_missing_input_fails_nonzero(tmp_path):
    r = _run(tmp_path / "absent.bam", tmp_path / "o.bam")
    assert r.returncode == 1
    assert "Failed to open BAM" in r.stderr


@pytest.mark.xfail(
    strict=True,
    reason="BUG: --sam-flag-exclude parses decimal only; help text example '0x400' is rejected",
)
def test_sam_flag_exclude_accepts_hex(bam, tmp_path):
    r = _run(bam, tmp_path / "hex.bam", "--sam-flag-exclude", "0x400")
    assert r.returncode == 0, r.stderr


def test_min_mapq_out_of_range_rejected(bam, tmp_path):
    r = _run(bam, tmp_path / "o.bam", "--min-mapq", "300")
    assert r.returncode == 2
    assert "invalid value" in r.stderr


def test_malformed_offset_is_silently_ignored(bam, tmp_path):
    # Pins current behaviour: '--offset 4' (no comma) parses to None, so no shift is applied.
    out = tmp_path / "noshift.bam"
    assert _run(bam, out, "--offset", "4").returncode == 0
    assert _by_name(out)["pe1"][1] == 1000
