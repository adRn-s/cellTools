"""cellFragCoverage-atac: binned fragment coverage, checked against hand-computed bins."""
import gzip
import subprocess

import pytest

from cellTools.cellfragcoverage_atac import _find

FRAGS = [
    ("chr1", 0, 100),    # bins 0,1
    ("chr1", 50, 120),   # bins 1,2
    ("chr1", 260, 261),  # bin 5
    ("chrX", 5, 10),     # chrom absent from sizes
]


@pytest.fixture
def inputs(tmp_path):
    frag = tmp_path / "f.tsv.gz"
    with gzip.open(frag, "wt") as fh:
        for i, (c, s, e) in enumerate(FRAGS):
            fh.write(f"{c}\t{s}\t{e}\tBC{i}-1\t1\n")
    sizes = tmp_path / "sizes.tsv"
    sizes.write_text("chr1\t300\nchr2\t200\n")
    return frag, sizes, tmp_path / "out.bg"


def run(frag, sizes, out, *extra):
    return subprocess.run(
        [_find(), "-i", str(frag), "-o", str(out), "--chrom-sizes", str(sizes),
         "--format", "bedgraph", *extra],
        capture_output=True, text=True, check=False,
    )


def read_bg(path):
    return [(c, int(s), int(e), float(v))
            for c, s, e, v in (ln.split("\t") for ln in path.read_text().splitlines())]


def test_raw_counts_overlap_and_merge(inputs):
    frag, sizes, out = inputs
    r = run(frag, sizes, out, "--bin-size", "50", "--normalize", "None")
    assert r.returncode == 0, r.stderr
    # bin0=1, bin1=2, bin2=1, bin5=1 ; fragment end is exclusive (e=100 -> last bin 1, not 2)
    assert read_bg(out) == [
        ("chr1", 0, 50, 1.0), ("chr1", 50, 100, 2.0),
        ("chr1", 100, 150, 1.0), ("chr1", 250, 300, 1.0),
    ]
    assert "chrX not in chrom sizes" in r.stderr


def test_cpm_scales_by_counted_fragments(inputs):
    frag, sizes, out = inputs
    assert run(frag, sizes, out, "--bin-size", "50").returncode == 0
    # 3 fragments land on known chroms -> CPM factor 1e6/3
    vals = [v for *_, v in read_bg(out)]
    assert vals == pytest.approx([1e6 / 3, 2e6 / 3, 1e6 / 3, 1e6 / 3], rel=1e-5)


def test_last_bin_clipped_to_chrom_length(inputs):
    frag, sizes, out = inputs
    sizes.write_text("chr1\t280\n")  # last bin 250-280 is partial
    assert run(frag, sizes, out, "--bin-size", "50", "--normalize", "None").returncode == 0
    assert read_bg(out)[-1] == ("chr1", 250, 280, 1.0)


def test_no_matching_chromosomes_fails(inputs):
    frag, sizes, out = inputs
    sizes.write_text("chr9\t300\n")
    r = run(frag, sizes, out)
    assert r.returncode != 0
    assert "no fragments counted" in r.stderr


def test_bad_normalize_fails(inputs):
    frag, sizes, out = inputs
    r = run(frag, sizes, out, "--normalize", "bogus")
    assert r.returncode != 0
    assert "unsupported --normalize" in r.stderr
