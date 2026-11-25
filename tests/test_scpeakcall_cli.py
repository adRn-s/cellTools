"""scPeakCall-rs end to end on synthetic fragments with two planted cluster-specific peaks.

Cluster A inserts at chr1:20,000 and a shared site at chr1:60,000; cluster B at chr1:40,000 and the
shared site. A third small cluster is below --min-cells. A blacklist covers chr1:20,000 in a second run.
Needs MACS3 (the `macs3` executable); skipped otherwise.
"""
import gzip
import random
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
N_CELLS = 60
SITES = {"A": [20_000, 60_000], "B": [40_000, 60_000]}


def _bin():
    exe = ROOT / "rust" / "target" / "release" / "scPeakCall-rs"
    if exe.exists():
        return str(exe)
    found = shutil.which("scPeakCall-rs")
    if found is None:
        pytest.skip("scPeakCall-rs not built (cargo build --release --manifest-path rust/Cargo.toml)")
    return found


def _macs3():
    venv = ROOT / ".venv" / "bin" / "macs3"
    found = str(venv) if venv.exists() else shutil.which("macs3")
    if found is None:
        pytest.skip("macs3 not installed")
    return found


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("scpeakcall")
    rng = random.Random(0)
    clusters = {}
    rows = []
    for name in ("A", "B"):
        for i in range(N_CELLS):
            bc = f"{name}{i:03d}-1"
            clusters[bc] = name
            for _ in range(60):
                site = rng.choice(SITES[name])
                s = site + rng.randint(-60, 60)
                rows.append(("chr1", s, s + rng.randint(60, 120), bc))
    for i in range(5):
        clusters[f"C{i}-1"] = "C"
    for _ in range(400):  # background everywhere, both clusters
        rows.append(("chr1", rng.randint(1_000, 99_000), 0, f"{rng.choice('AB')}{rng.randint(0, N_CELLS - 1):03d}-1"))
    rows = [(c, s, e if e else s + 80, b) for c, s, e, b in rows]
    rows.sort(key=lambda r: (r[0], r[1]))
    with gzip.open(d / "frags.tsv.gz", "wt") as f:
        f.write("# comment\n")
        for c, s, e, b in rows:
            f.write(f"{c}\t{s}\t{e}\t{b}\t1\n")
    (d / "clusters.tsv").write_text("".join(f"{b}\t{c}\n" for b, c in clusters.items()))
    (d / "sizes.tsv").write_text("chr1\t100000\n")
    (d / "bl.bed").write_text("chr1\t19500\t20500\n")
    return d


def _run(data, out, *extra):
    return subprocess.run(
        [_bin(), "--fragments", str(data / "frags.tsv.gz"), "--clusters", str(data / "clusters.tsv"),
         "--chrom-sizes", str(data / "sizes.tsv"), "--macs3", _macs3(), "--outdir", str(out),
         "--min-cells", "20", *extra],
        capture_output=True, text=True, check=False,
    )


def _union(out):
    return [l.split("\t") for l in (out / "union.bed").read_text().splitlines()]


def test_union_has_cluster_specific_and_shared_peaks_without_overlap(data, tmp_path):
    out = tmp_path / "o"
    r = _run(data, out)
    assert r.returncode == 0, r.stderr
    assert "1 cluster(s) with < 20 cells skipped" in r.stderr
    rows = _union(out)
    centres = [(int(r_[1]) + int(r_[2])) // 2 for r_ in rows]
    for site in (20_000, 40_000, 60_000):
        assert any(abs(c - site) < 150 for c in centres), (site, centres)
    assert all(int(r_[2]) - int(r_[1]) == 501 for r_ in rows)
    starts = [int(r_[1]) for r_ in rows]
    assert starts == sorted(starts)
    assert all(b - a >= 501 for a, b in zip(starts, starts[1:]))
    near = lambda site: [r_[3] for r_ in rows if abs((int(r_[1]) + int(r_[2])) // 2 - site) < 150]
    assert near(20_000) == ["A"] and near(40_000) == ["B"]
    summ = (out / "summary.tsv").read_text().splitlines()
    assert summ[0].split("\t") == ["cluster", "cells", "fragments", "peaks", "union_peaks", "frip"]
    assert [l.split("\t")[0] for l in summ[1:]] == ["A", "B", "union"]
    frip = float(summ[-1].split("\t")[-1])
    assert 0.5 < frip <= 1.0
    assert not (out / "tmp").exists()


def test_blacklist_removes_the_peak_it_covers(data, tmp_path):
    out = tmp_path / "o"
    r = _run(data, out, "--blacklist", str(data / "bl.bed"))
    assert r.returncode == 0, r.stderr
    assert "overlap --blacklist" in r.stderr
    centres = [(int(r_[1]) + int(r_[2])) // 2 for r_ in _union(out)]
    assert not any(abs(c - 20_000) < 400 for c in centres)
    assert any(abs(c - 40_000) < 150 for c in centres)


def test_peaks_on_contigs_absent_from_chrom_sizes_are_dropped_and_counted(data, tmp_path):
    frags = tmp_path / "f.tsv.gz"
    with gzip.open(data / "frags.tsv.gz", "rt") as src, gzip.open(frags, "wt") as dst:
        dst.write(src.read())
        for bc in [f"A{i:03d}-1" for i in range(N_CELLS)]:
            for _ in range(5):
                dst.write(f"chrUn_x\t5000\t5100\t{bc}\t1\n")
    out = tmp_path / "o"
    r = subprocess.run(
        [_bin(), "--fragments", str(frags), "--clusters", str(data / "clusters.tsv"),
         "--chrom-sizes", str(data / "sizes.tsv"), "--macs3", _macs3(), "--outdir", str(out),
         "--min-cells", "20"],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 0, r.stderr
    assert "peaks dropped (contig not in --chrom-sizes)" in r.stderr
    assert all(r_[0] == "chr1" for r_ in _union(out))


def test_missing_macs3_fails_with_hint(data, tmp_path):
    r = subprocess.run(
        [_bin(), "--fragments", str(data / "frags.tsv.gz"), "--clusters", str(data / "clusters.tsv"),
         "--chrom-sizes", str(data / "sizes.tsv"), "--macs3", "/nonexistent/macs3",
         "--outdir", str(tmp_path / "o"), "--min-cells", "20"],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 1
    assert "is MACS3 installed" in r.stderr


def test_two_column_check_rejects_bad_cluster_file(data, tmp_path):
    bad = tmp_path / "bad.tsv"
    bad.write_text("A001-1\tA\textra\n")
    r = subprocess.run(
        [_bin(), "--fragments", str(data / "frags.tsv.gz"), "--clusters", str(bad),
         "--chrom-sizes", str(data / "sizes.tsv"), "--outdir", str(tmp_path / "o")],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 1
    assert "expected 2 tab-separated columns" in r.stderr
