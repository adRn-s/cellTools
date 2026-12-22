"""cellPeakCall-atac-rs end to end on synthetic fragments with two planted cluster-specific peaks.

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
    exe = ROOT / "rust" / "target" / "release" / "cellPeakCall-atac-rs"
    if exe.exists():
        return str(exe)
    found = shutil.which("cellPeakCall-atac-rs")
    if found is None:
        pytest.skip("cellPeakCall-atac-rs not built (cargo build --release --manifest-path rust/Cargo.toml)")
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
    return [ln.split("\t") for ln in (out / "union.bed").read_text().splitlines()]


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
    assert [ln.split("\t")[0] for ln in summ[1:]] == ["A", "B", "union"]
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


def _run_min(data, out, *min_cells):
    return subprocess.run(
        [_bin(), "--fragments", str(data / "frags.tsv.gz"), "--clusters", str(data / "clusters.tsv"),
         "--chrom-sizes", str(data / "sizes.tsv"), "--macs3", _macs3(), "--outdir", str(out), *min_cells],
        capture_output=True, text=True, check=False,
    )


def test_skipped_clusters_are_named_on_stderr(data, tmp_path):
    r = _run(data, tmp_path / "o")
    assert r.returncode == 0, r.stderr
    assert "1 cluster(s) with < 20 cells skipped: C (5 cells)" in r.stderr


def test_default_min_cells_is_still_50(data, tmp_path):
    r = _run_min(data, tmp_path / "o")  # A and B have 60 cells, C has 5
    assert r.returncode == 0, r.stderr
    assert "with < 50 cells skipped: C (5 cells)" in r.stderr
    assert "min-cells auto" not in r.stderr and "kept (smallest" not in r.stderr


def test_auto_keeps_deep_clusters_skips_tiny_ones_and_reports_the_rule(data, tmp_path):
    fixed, auto = tmp_path / "fixed", tmp_path / "auto"
    assert _run(data, fixed).returncode == 0
    r = _run_min(data, auto, "--min-cells", "auto:3000")  # A and B hold about 3.8k fragments each
    assert r.returncode == 0, r.stderr
    assert "min-cells auto (>= 3000 fragments and >= 10 cells); 2 kept (smallest 60 cells), 1 skipped" in r.stderr
    assert "1 cluster(s) skipped (auto: < 3000 fragments or < 10 cells): C (5 cells)" in r.stderr
    assert (auto / "union.bed").read_text() == (fixed / "union.bed").read_text()
    assert [ln.split("\t")[0] for ln in (auto / "summary.tsv").read_text().splitlines()[1:]] == ["A", "B", "union"]


def test_auto_depth_cut_between_two_clusters_keeps_only_the_deeper_one(data, tmp_path):
    fixed = tmp_path / "fixed"
    assert _run(data, fixed).returncode == 0
    rows = [ln.split("\t") for ln in (fixed / "summary.tsv").read_text().splitlines()[1:3]]
    depth = {r_[0]: int(r_[2]) for r_ in rows}
    assert depth["A"] != depth["B"], depth
    deep, shallow = sorted(depth, key=depth.get, reverse=True)
    cut = depth[shallow] + 1
    out = tmp_path / "o"
    r = _run_min(data, out, "--min-cells", f"auto:{cut}")
    assert r.returncode == 0, r.stderr
    assert f"{shallow} (60 cells, {depth[shallow]} fragments)" in r.stderr
    assert [ln.split("\t")[0] for ln in (out / "summary.tsv").read_text().splitlines()[1:]] == [deep, "union"]
    assert not (out / "tmp").exists()


def test_auto_fails_clearly_when_no_cluster_is_deep_enough(data, tmp_path):
    r = _run_min(data, tmp_path / "o", "--min-cells", "auto:100000000")
    assert r.returncode == 1
    assert "no cluster reaches --min-cells auto (>= 100000000 fragments" in r.stderr


def test_min_cells_rejects_garbage(data, tmp_path):
    for bad in ("many", "auto:", "auto:0", "-1"):
        r = _run_min(data, tmp_path / "o", f"--min-cells={bad}")
        assert r.returncode != 0, bad


def test_plain_auto_scales_the_depth_with_chrom_sizes(data, tmp_path):
    r = _run_min(data, tmp_path / "o", "--min-cells", "auto")  # 100 kb genome: 90 per Mb = 9 fragments
    assert r.returncode == 0, r.stderr
    assert "min-cells auto (>= 9 fragments and >= 10 cells); 2 kept" in r.stderr
