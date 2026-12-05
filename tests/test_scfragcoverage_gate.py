"""Gate for cellFragCoverage-atac on real PBMC 3k data: independent numpy recount of every bin."""
import gzip
import subprocess
from pathlib import Path

import numpy as np
import pytest

from cellTools.cellfragcoverage_atac import _find

DATA = Path(__file__).resolve().parents[1] / "data" / "pbmc_granulocyte_sorted_3k"
FRAGS = DATA / "chr21_cells.fragments.tsv.gz"
BAM = DATA / "split_bam" / "graphclust_8.bam"
BIN = 50

pytestmark = pytest.mark.skipif(not (FRAGS.exists() and BAM.exists()), reason="PBMC 3k data not present")


def _run(out, *extra):
    r = subprocess.run(
        [_find(), "-i", str(FRAGS), "-o", str(out), "--chrom-sizes", str(BAM), "--format", "bedgraph", *extra],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 0, r.stderr
    return r


def _bins(bedgraph, chrom, nbins, bin_size=BIN):
    v = np.zeros(nbins)
    for ln in Path(bedgraph).read_text().splitlines():
        c, s, e, x = ln.split("\t")
        if c == chrom:
            v[int(s) // bin_size : -(-int(e) // bin_size)] = float(x)
    return v


def _recount(bin_size):
    """Independent per-bin chr21 counts and chr21 fragment total, straight from the fragments file."""
    import pysam

    length = pysam.AlignmentFile(str(BAM)).get_reference_length("chr21")
    cnt = np.zeros(-(-length // bin_size))
    total = 0
    with gzip.open(FRAGS, "rt") as fh:
        for ln in fh:
            c, s, e = ln.split("\t", 3)[:3]
            if c != "chr21":
                continue
            total += 1
            cnt[int(s) // bin_size : (int(e) - 1) // bin_size + 1] += 1
    return cnt, total


@pytest.fixture(scope="module")
def recount():
    return _recount(BIN)


def test_raw_bins_equal_independent_recount(tmp_path, recount):
    cnt, _ = recount
    _run(tmp_path / "o.bg", "--normalize", "None")
    assert np.array_equal(_bins(tmp_path / "o.bg", "chr21", len(cnt)), cnt)


def test_cpm_scale_is_1e6_over_fragment_count(tmp_path, recount):
    cnt, total = recount
    _run(tmp_path / "o.bg", "--normalize", "CPM")
    got = _bins(tmp_path / "o.bg", "chr21", len(cnt))
    np.testing.assert_allclose(got, cnt * 1e6 / total, rtol=1e-5)


def test_bin_size_250_equals_independent_recount(tmp_path):
    cnt, _ = _recount(250)
    _run(tmp_path / "o.bg", "--normalize", "None", "--bin-size", "250")
    assert np.array_equal(_bins(tmp_path / "o.bg", "chr21", len(cnt), 250), cnt)


def test_region_restricts_output(tmp_path):
    _run(tmp_path / "o.bg", "--normalize", "None", "--region", "chr21")
    chroms = {ln.split("\t")[0] for ln in (tmp_path / "o.bg").read_text().splitlines()}
    assert chroms == {"chr21"}


def test_bigwig_and_bedgraph_agree(tmp_path, recount):
    pyBigWig = pytest.importorskip("pyBigWig")
    cnt, _ = recount
    _run(tmp_path / "o.bg", "--normalize", "None")
    r = subprocess.run(
        [_find(), "-i", str(FRAGS), "-o", str(tmp_path / "o.bw"), "--chrom-sizes", str(BAM), "--normalize", "None"],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 0, r.stderr
    bw = pyBigWig.open(str(tmp_path / "o.bw"))
    got = np.zeros(len(cnt))
    for s, e, v in bw.intervals("chr21"):
        got[s // BIN : -(-e // BIN)] = v
    assert np.array_equal(got, cnt)
