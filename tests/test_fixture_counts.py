"""CI-visible count tests on the tiny chr21 fixture (tests/fixtures/).

Expected values come from the brute-force references in tests/reference_counts.py,
not from the Rust binary's own output.
"""
import gzip
import subprocess
from pathlib import Path

import anndata
import numpy as np
import pytest
import scipy.sparse as sp
from reference_counts import reference_counts, reference_peak_counts, reference_tss_counts

from cellTools._bin import find_binary

FIX = Path(__file__).resolve().parent / "fixtures"
FRAG = FIX / "chr21_fragments.tsv.gz"
GTF = FIX / "chr21_genes.gtf.gz"
SIZES = FIX / "chr21.chrom.sizes"
CONTIGS = {"chr21"}


def _sizes():
    return [(ln.split()[0], int(ln.split()[1])) for ln in SIZES.read_text().splitlines() if ln.strip()]


def _count(tmp_path, *extra):
    out = tmp_path / "o.zarr"
    r = subprocess.run(
        [find_binary("scCountMatrix-rs"), "-i", str(FRAG), "-o", str(out), "--chrom-sizes", str(SIZES),
         "-p", "2", "--standard", "archr", *extra],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 0, r.stderr
    return anndata.read_zarr(out)


def test_bins_counts_equal_bruteforce(tmp_path):
    a = _count(tmp_path, "--bins", "500")
    ref = reference_counts(FRAG, _sizes(), CONTIGS, tile=500)
    bcs = list(a.obs_names)
    n_tiles = a.n_vars
    got = a.X.toarray() if sp.issparse(a.X) else np.asarray(a.X)
    idx = {b: i for i, b in enumerate(bcs)}
    names = list(a.var_names)
    for (bc, c, tile), v in ref.items():
        col = names.index(f"{c}:{tile * 500}-{(tile + 1) * 500 - 1}")
        assert got[idx[bc], col] == v, (bc, c, tile)
    assert int(got.sum()) == sum(ref.values())
    assert n_tiles > 0


def test_peaks_counts_equal_bruteforce(tmp_path):
    peaks = tmp_path / "peaks.bed"
    peaks.write_text("chr21\t5030600\t5031300\tp1\nchr21\t5031200\t5031500\tp2\n")
    a = _count(tmp_path, "--peaks", str(peaks))
    ref = reference_peak_counts(FRAG, _sizes(), CONTIGS, peaks)
    got = a.X.toarray() if sp.issparse(a.X) else np.asarray(a.X)
    bcs = {b: i for i, b in enumerate(a.obs_names)}
    names = {n: j for j, n in enumerate(a.var_names)}
    for (bc, feat), v in ref.items():
        assert got[bcs[bc], names[feat]] == v, (bc, feat)


def test_tss_counts_equal_bruteforce(tmp_path):
    a = _count(tmp_path, "--tss", str(GTF), "--tss-feature", "gene", "--flank", "2000")
    ref = reference_tss_counts(FRAG, _sizes(), CONTIGS, GTF, flank=2000)
    got = a.X.toarray() if sp.issparse(a.X) else np.asarray(a.X)
    bcs = {b: i for i, b in enumerate(a.obs_names)}
    names = {n: j for j, n in enumerate(a.var_names)}
    for (bc, feat), v in ref.items():
        assert got[bcs[bc], names[feat]] == v, (bc, feat)


def _gene_reference(upstream=2000, downstream=0):
    """Brute-force gene counts from the GTF rules, not the binary.

    Per transcript: window [left-up, right+down] (0-based) on '+', [left-down, right+up] on '-'.
    A fragment adds 1 to a window if either insertion (start+1, end) lies in it. Gene = max over its windows.
    """
    import re

    genes = {}
    for line in gzip.open(GTF, "rt"):
        f = line.rstrip("\n").split("\t")
        if f[2] != "transcript":
            continue
        name = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
        left, right = int(f[3]) - 1, int(f[4]) - 1
        if f[6] == "-":
            ws, we = left - downstream, right + upstream
        else:
            ws, we = left - upstream, right + downstream
        genes.setdefault(name, []).append((f[0], max(ws, 0), max(we, 0)))
    names = list(genes)
    counts = {}
    for bc, chrom, s1, e in _fragments_for_gene():
        for name in names:
            hit = 0
            for c, ws, we in genes[name]:
                if c == chrom and any(ws <= p < we for p in (s1 - 1, e)):
                    hit = 1
                    break
            if hit:
                counts[(bc, name)] = counts.get((bc, name), 0) + 1
    return names, counts


def _fragments_for_gene(min_frag=10, max_frag=2000):
    sizes = dict(_sizes())
    with gzip.open(FRAG, "rt") as fh:
        for line in fh:
            c, s, e, bc = line.split("\t", 4)[:4]
            if c != "chr21":
                continue
            s1, e = int(s) + 1, int(e)
            w = e - s1 + 1
            if w < min_frag or w > max_frag or s1 < 1 or e > sizes[c]:
                continue
            yield bc, c, s1, e


def test_gene_matrix_equals_bruteforce(tmp_path):
    out = tmp_path / "g.zarr"
    r = subprocess.run(
        [find_binary("scGeneMatrix-rs"), "-i", str(FRAG), "-o", str(out), "--chrom-sizes", str(SIZES),
         "--genes", str(GTF), "-p", "2"],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 0, r.stderr
    a = anndata.read_zarr(out)
    names, ref = _gene_reference()
    got = a.X.toarray() if sp.issparse(a.X) else np.asarray(a.X)
    bcs = {b: i for i, b in enumerate(a.obs_names)}
    cols = {n: j for j, n in enumerate(a.var_names)}
    assert set(names) == set(cols)
    for bc in bcs:
        for name in names:
            assert got[bcs[bc], cols[name]] == ref.get((bc, name), 0), (bc, name)


@pytest.mark.xfail(strict=False, reason="scGeneMatrix obs order differs between runs; fix is on a parallel branch (until merged)")
def test_gene_matrix_obs_order_deterministic(tmp_path):
    orders = []
    for i in range(2):
        out = tmp_path / f"g{i}.zarr"
        subprocess.run(
            [find_binary("scGeneMatrix-rs"), "-i", str(FRAG), "-o", str(out), "--chrom-sizes", str(SIZES),
             "--genes", str(GTF), "-p", "4"],
            capture_output=True, text=True, check=True,
        )
        orders.append(list(anndata.read_zarr(out).obs_names))
    assert orders[0] == orders[1]
