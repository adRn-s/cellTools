import sys

import pysam
import pytest

from scdeeptools.scsplit import _safe, main, read_clusters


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


def test_split_bam(tmp_path, capsys):
    _bam(tmp_path / "x.bam")
    (tmp_path / "c.tsv").write_text("AAA\tc1\nCCC\tc2\n")
    main(["-i", str(tmp_path / "x.bam"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])

    assert (tmp_path / "o" / "c1.bam.bai").exists()
    assert (tmp_path / "o" / "c2.bam.bai").exists()
    n = {k: pysam.AlignmentFile(str(tmp_path / "o" / f"{k}.bam")).count() for k in ("c1", "c2")}
    assert n == {"c1": 2, "c2": 1}
    assert "c1\t2" in capsys.readouterr().err
    assert not (tmp_path / "o" / "c3.bam").exists()


def test_split_fragments(tmp_path, capsys):
    raw = tmp_path / "f.tsv"
    raw.write_text("chr1\t1\t50\tAAA\t1\nchr1\t5\t60\tCCC\t2\nchr1\t9\t70\tAAA\t1\n")
    pysam.tabix_index(str(raw), preset="bed", force=True)
    (tmp_path / "c.tsv").write_text("AAA\tc1\nCCC\tc2\n")
    main(["-i", str(tmp_path / "f.tsv.gz"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])

    assert (tmp_path / "o" / "c1.fragments.tsv.gz.tbi").exists()
    assert (tmp_path / "o" / "c2.fragments.tsv.gz.tbi").exists()
    assert len(list(pysam.TabixFile(str(tmp_path / "o" / "c1.fragments.tsv.gz")).fetch())) == 2
    assert len(list(pysam.TabixFile(str(tmp_path / "o" / "c2.fragments.tsv.gz")).fetch())) == 1
    assert "c1\t2" in capsys.readouterr().err


def test_read_clusters_rejects_bad_row(tmp_path):
    (tmp_path / "c.tsv").write_text("AAA\tc1\textra\tcol\n")
    with pytest.raises(ValueError):
        read_clusters(tmp_path / "c.tsv")


def test_read_clusters_rejects_filename_collision(tmp_path):
    (tmp_path / "c_clash.tsv").write_text("AAA\ta/b\nCCC\ta_b\n")
    with pytest.raises(ValueError, match="both map to file name"):
        read_clusters(tmp_path / "c_clash.tsv")


def test_safe_umlauts_and_collision(tmp_path):
    assert _safe("Gränze") == "Gr_nze"
    (tmp_path / "c_clash.tsv").write_text("AAA\ta/b\nCCC\ta_b\n")
    with pytest.raises(ValueError, match="both map to file name"):
        read_clusters(tmp_path / "c_clash.tsv")


def test_read_clusters_last_wins_and_skips_comments(tmp_path):
    (tmp_path / "c.tsv").write_text("# hdr\n\nAAA\tc1\nAAA\tc2\n")
    assert read_clusters(tmp_path / "c.tsv") == {"AAA": "c2"}


def test_barcode_suffix_is_not_normalised(tmp_path):
    _bam(tmp_path / "x.bam")
    (tmp_path / "c.tsv").write_text("AAA-1\tc1\n")
    with pytest.raises(SystemExit, match="no records matched"):
        main(["-i", str(tmp_path / "x.bam"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])


def _many_cluster_fixture(tmp_path, n):
    """Tabix fragments with n barcodes, one fragment each; clusters.tsv maps barcode i -> cluster i."""
    raw = tmp_path / "m.tsv"
    raw.write_text("".join(f"chr1\t{i}\t{i + 50}\tBC{i:04d}\t1\n" for i in range(n)))
    pysam.tabix_index(str(raw), preset="bed", force=True)
    (tmp_path / "mc.tsv").write_text("".join(f"BC{i:04d}\tc{i}\n" for i in range(n)))
    return tmp_path / "m.tsv.gz", tmp_path / "mc.tsv"


def _run_limited(tmp_path, soft, hard, n):
    import resource
    import subprocess

    frag, clus = _many_cluster_fixture(tmp_path, n)
    code = (
        "import sys; from scdeeptools.scsplit import main; "
        f"main(['-i', r'{frag}', '-c', r'{clus}', '-o', r'{tmp_path / 'o'}'])"
    )

    def limit():
        resource.setrlimit(resource.RLIMIT_NOFILE, (soft, hard))

    return subprocess.run([sys.executable, "-c", code], check=False, preexec_fn=limit, capture_output=True, text=True)


def test_soft_nofile_limit_is_raised_to_hard(tmp_path):
    # soft 128 cannot hold 200 cluster files; hard 4096 can. scSplit must raise soft itself.
    r = _run_limited(tmp_path, soft=128, hard=4096, n=200)
    assert r.returncode == 0, r.stderr
    assert len(list((tmp_path / "o").glob("*.fragments.tsv.gz"))) == 200


def test_1000_clusters_under_default_style_soft_limit(tmp_path):
    r = _run_limited(tmp_path, soft=256, hard=8192, n=1000)
    assert r.returncode == 0, r.stderr
    assert len(list((tmp_path / "o").glob("*.fragments.tsv.gz"))) == 1000


def test_too_few_files_even_at_hard_limit_exits_before_writing(tmp_path):
    r = _run_limited(tmp_path, soft=128, hard=128, n=200)
    assert r.returncode != 0 and "hard limit is 128" in r.stderr
    assert not (tmp_path / "o").exists()


def test_no_overwrite_refuses_existing_output(tmp_path):
    _bam(tmp_path / "x.bam")
    (tmp_path / "c.tsv").write_text("AAA\tc1\nCCC\tc2\n")
    args = ["-i", str(tmp_path / "x.bam"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")]
    main(args)
    before = (tmp_path / "o" / "c1.bam").stat().st_mtime_ns
    with pytest.raises(SystemExit, match="--no-overwrite"):
        main([*args, "--no-overwrite"])
    assert (tmp_path / "o" / "c1.bam").stat().st_mtime_ns == before
