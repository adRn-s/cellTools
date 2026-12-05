"""cellSplit CLI tests: run the real cellSplit-rs binary (via the wrapper) on tiny inputs."""
import subprocess
import sys

import pysam
import pytest

from cellTools.cellsplit import main


def _bam(path):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as fh:
        for i, (pos, cb) in enumerate([(10, "AAA"), (20, "CCC"), (30, "AAA"), (40, "GGG"), (50, None)]):
            a = pysam.AlignedSegment(fh.header)
            a.query_name = f"r{i}"
            a.query_sequence = "ACGT"
            a.flag = 0
            a.reference_id = 0
            a.reference_start = pos
            a.mapping_quality = 60
            a.cigarstring = "4M"
            if cb:
                a.set_tag("CB", cb)
            fh.write(a)
    pysam.index(str(path))


def _fragments(tmp_path):
    raw = tmp_path / "f.tsv"
    raw.write_text("chr1\t1\t50\tAAA\t1\nchr1\t5\t60\tCCC\t2\nchr1\t9\t70\tAAA\t1\n")
    pysam.tabix_index(str(raw), preset="bed", force=True)
    return tmp_path / "f.tsv.gz"


def test_split_bam(tmp_path):
    _bam(tmp_path / "x.bam")
    (tmp_path / "c.tsv").write_text("AAA\tc1\nCCC\tc2\n")
    with pytest.raises(SystemExit) as exc:
        main(["-i", str(tmp_path / "x.bam"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])
    assert exc.value.code == 0

    assert (tmp_path / "o" / "c1.bam.bai").exists()
    assert (tmp_path / "o" / "c2.bam.bai").exists()
    n = {k: pysam.AlignmentFile(str(tmp_path / "o" / f"{k}.bam")).count() for k in ("c1", "c2")}
    assert n == {"c1": 2, "c2": 1}
    assert not (tmp_path / "o" / "c3.bam").exists()


def test_split_fragments(tmp_path):
    frag = _fragments(tmp_path)
    (tmp_path / "c.tsv").write_text("AAA\tc1\nCCC\tc2\n")
    with pytest.raises(SystemExit) as exc:
        main(["-i", str(frag), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])
    assert exc.value.code == 0

    assert (tmp_path / "o" / "c1.fragments.tsv.gz.tbi").exists()
    with pysam.TabixFile(str(tmp_path / "o" / "c1.fragments.tsv.gz")) as tb:
        assert len(list(tb.fetch())) == 2


def test_barcode_suffix_is_not_normalised(tmp_path):
    _bam(tmp_path / "x.bam")
    (tmp_path / "c.tsv").write_text("AAA-1\tc1\n")
    with pytest.raises(SystemExit) as exc:
        main(["-i", str(tmp_path / "x.bam"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])
    assert exc.value.code == 1


def test_wrapper_passes_exit_code_and_stderr_through(tmp_path):
    """A malformed --clusters line is rejected by the binary; wrapper must surface that error and exit 1."""
    _bam(tmp_path / "x.bam")
    (tmp_path / "c.tsv").write_text("AAA\tc1\textra\n")
    r = subprocess.run(
        [sys.executable, "-m", "cellTools.cellsplit", "-i", str(tmp_path / "x.bam"),
         "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 1
    assert "expected 2 columns, got 3" in r.stderr
    assert "Error: " not in r.stdout


def test_filename_collision_rejected(tmp_path):
    _bam(tmp_path / "x.bam")
    (tmp_path / "c.tsv").write_text("AAA\ta/b\nCCC\ta_b\n")
    with pytest.raises(SystemExit) as exc:
        main(["-i", str(tmp_path / "x.bam"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])
    assert exc.value.code == 1
