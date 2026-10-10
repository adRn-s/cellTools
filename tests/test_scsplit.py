import pysam

from scdeeptools.scsplit import main, read_clusters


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


def test_split_bam(tmp_path):
    _bam(tmp_path / "x.bam")
    (tmp_path / "c.tsv").write_text("AAA\tc1\nCCC\tc2\n")
    main(["-i", str(tmp_path / "x.bam"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])
    n = {k: pysam.AlignmentFile(str(tmp_path / "o" / f"{k}.bam")).count() for k in ("c1", "c2")}
    assert n == {"c1": 2, "c2": 1}
    assert not (tmp_path / "o" / "c3.bam").exists()


def test_split_fragments(tmp_path):
    raw = tmp_path / "f.tsv"
    raw.write_text("chr1\t1\t50\tAAA\t1\nchr1\t5\t60\tCCC\t2\nchr1\t9\t70\tAAA\t1\n")
    pysam.tabix_index(str(raw), preset="bed", force=True)
    (tmp_path / "c.tsv").write_text("AAA\tc1\nCCC\tc2\n")
    main(["-i", str(tmp_path / "f.tsv.gz"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])
    assert len(list(pysam.TabixFile(str(tmp_path / "o" / "c1.fragments.tsv.gz")).fetch())) == 2
    assert len(list(pysam.TabixFile(str(tmp_path / "o" / "c2.fragments.tsv.gz")).fetch())) == 1


def test_read_clusters_rejects_bad_row(tmp_path):
    (tmp_path / "c.tsv").write_text("AAA\tc1\textra\tcol\n")
    import pytest
    with pytest.raises(ValueError):
        read_clusters(tmp_path / "c.tsv")


def test_read_clusters_rejects_filename_collision(tmp_path):
    import pytest
    (tmp_path / "c.tsv").write_text("AAA\ta/b\nCCC\ta_b\n")
    with pytest.raises(ValueError, match="file name"):
        read_clusters(tmp_path / "c.tsv")


def test_read_clusters_last_wins_and_skips_comments(tmp_path):
    (tmp_path / "c.tsv").write_text("# hdr\n\nAAA\tc1\nAAA\tc2\n")
    assert read_clusters(tmp_path / "c.tsv") == {"AAA": "c2"}


def test_barcode_suffix_is_not_normalised(tmp_path):
    import pytest
    _bam(tmp_path / "x.bam")
    (tmp_path / "c.tsv").write_text("AAA-1\tc1\n")
    with pytest.raises(SystemExit):
        main(["-i", str(tmp_path / "x.bam"), "-c", str(tmp_path / "c.tsv"), "-o", str(tmp_path / "o")])
