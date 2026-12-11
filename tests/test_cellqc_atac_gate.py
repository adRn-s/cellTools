"""cellQC-atac: the pass_qc gate, the --barcodes whitelist and the exit codes, on synthetic fragments.

30 cells have 1800-2090 fragments, 10 cells have 10 (the low outliers), and `other` is a barcode that is
not in the store. The store also has `ghost`, a cell with no fragment at all.
"""
import random
import subprocess

import pandas as pd
import pytest

from cellTools import cellqc_atac

anndata = pytest.importorskip("anndata")
pysam = pytest.importorskip("pysam")

GOOD = [f"good{i:02d}" for i in range(30)]
LOW = [f"low{i:02d}" for i in range(10)]
CELLS = GOOD + LOW + ["ghost"]


@pytest.fixture(scope="module")
def frag(tmp_path_factory):
    d = tmp_path_factory.mktemp("qcatac")
    rng = random.Random(3)
    rows = []
    for i, bc in enumerate(GOOD):
        rows += [("chr1", s, s + rng.randint(50, 300), bc, 1) for s in (rng.randint(0, 900_000) for _ in range(1800 + 10 * i))]
    for bc in LOW:
        rows += [("chr1", s, s + 100, bc, 1) for s in (rng.randint(0, 900_000) for _ in range(10))]
    rows += [("chr1", s, s + 100, "other", 1) for s in (rng.randint(0, 900_000) for _ in range(5000))]
    raw = d / "frag.tsv"
    raw.write_text("".join("\t".join(map(str, r)) + "\n" for r in sorted(rows)))
    pysam.tabix_index(str(raw), preset="bed", force=True)
    (d / "cells.txt").write_text("\n".join(CELLS) + "\n")
    return d, str(raw) + ".gz"


def _run(frag, tmp_path, *extra):
    _, f = frag
    out = tmp_path / "qc.tsv"
    r = subprocess.run([cellqc_atac._find(), "-f", f, "-o", str(out), *extra], capture_output=True, text=True, check=False)
    return r, out


def test_default_gate_marks_low_cells_and_keeps_every_barcode(frag, tmp_path):
    r, out = _run(frag, tmp_path)
    assert r.returncode == 0, r.stderr
    qc = pd.read_csv(out, sep="\t", index_col="barcode")
    assert list(qc.columns)[-1] == "pass_qc" and qc["pass_qc"].dtype == bool
    assert set(qc.index) == set(GOOD) | set(LOW) | {"other"}  # nothing is filtered
    assert qc.loc[GOOD, "pass_qc"].all() and qc.loc["other", "pass_qc"]
    assert not qc.loc[LOW, "pass_qc"].any()


def test_barcodes_whitelist_orders_rows_and_zero_fills(frag, tmp_path):
    d, _ = frag
    r, out = _run(frag, tmp_path, "--barcodes", str(d / "cells.txt"))
    assert r.returncode == 0, r.stderr
    qc = pd.read_csv(out, sep="\t", index_col="barcode")
    assert list(qc.index) == CELLS  # file order, `other` dropped, `ghost` present
    assert qc.loc["ghost", "n_fragments"] == 0 and not qc.loc["ghost", "pass_qc"]
    assert (qc.loc[GOOD, "n_fragments"] == [1800 + 10 * i for i in range(30)]).all()


def test_auto_threshold_lands_in_the_bulk(frag, tmp_path):
    d, _ = frag
    r, out = _run(frag, tmp_path, "--barcodes", str(d / "cells.txt"), "--min-fragments", "auto")
    assert r.returncode == 0, r.stderr
    assert "auto min_fragments" in r.stderr
    qc = pd.read_csv(out, sep="\t", index_col="barcode")
    assert qc.loc[GOOD, "pass_qc"].all()
    assert not qc.loc[LOW + ["ghost"], "pass_qc"].any()


def test_invalid_threshold_and_tsse_without_tss_are_rejected(frag, tmp_path):
    r, _ = _run(frag, tmp_path, "--min-fragments", "bogus")
    assert r.returncode == 1 and "invalid --min-fragments" in r.stderr
    r, _ = _run(frag, tmp_path, "--min-tsse", "5")
    assert r.returncode == 1 and "--min-tsse needs --tss" in r.stderr


def test_no_passing_cell_exits_2_but_writes_the_table(frag, tmp_path):
    r, out = _run(frag, tmp_path, "--min-fragments", "1e9")
    assert r.returncode == 2
    assert "no cells pass QC" in r.stderr
    assert not pd.read_csv(out, sep="\t")["pass_qc"].any()


def test_tsse_gate_applies_only_with_tss(frag, tmp_path):
    d, _ = frag
    tss = tmp_path / "tss.bed"
    tss.write_text("chr1\t450000\t+\n")
    r, out = _run(frag, tmp_path, "--barcodes", str(d / "cells.txt"), "--tss", str(tss), "--min-tsse", "1e9")
    assert r.returncode == 2, r.stderr
    qc = pd.read_csv(out, sep="\t", index_col="barcode")
    assert "TSS_enrichment" in qc.columns and not qc["pass_qc"].any()
    r, out = _run(frag, tmp_path, "--barcodes", str(d / "cells.txt"), "--tss", str(tss), "--min-tsse", "0")
    assert r.returncode == 0, r.stderr
    assert pd.read_csv(out, sep="\t", index_col="barcode").loc[GOOD, "pass_qc"].all()


def _store(path):
    a = anndata.AnnData(X=__import__("numpy").zeros((len(CELLS), 3)))
    a.obs_names = CELLS
    a.write_zarr(path)
    return path


def test_wrapper_appends_metrics_and_pass_qc_to_the_store(frag, tmp_path):
    _, f = frag
    z = _store(tmp_path / "s.zarr")
    cellqc_atac.main(["-i", str(z), "-f", f])
    obs = anndata.read_zarr(z).obs
    assert list(obs.index) == CELLS
    assert obs["pass_qc"].dtype == bool
    assert obs["pass_qc"].sum() == len(GOOD)
    for col in ("n_fragments", "mean_fragment_length", "median_fragment_length", "nucleosome_ratio", "FRiP", "TSS_enrichment"):
        assert col in obs.columns


def test_wrapper_table_option_keeps_a_tsv_copy(frag, tmp_path):
    _, f = frag
    z = _store(tmp_path / "s.zarr")
    cellqc_atac.main(["-i", str(z), "-f", f, "--table", str(tmp_path / "qc.tsv")])
    t = pd.read_csv(tmp_path / "qc.tsv", sep="\t", index_col="barcode")
    assert list(t.index) == CELLS and list(t.columns)[-1] == "pass_qc"
    assert (t["pass_qc"].to_numpy() == anndata.read_zarr(z).obs["pass_qc"].to_numpy()).all()


def test_wrapper_exits_2_when_nothing_passes_but_still_writes(frag, tmp_path):
    _, f = frag
    z = _store(tmp_path / "s.zarr")
    with pytest.raises(SystemExit) as e:
        cellqc_atac.main(["-i", str(z), "-f", f, "--min-fragments", "1e9"])
    assert e.value.code == 2
    assert not anndata.read_zarr(z).obs["pass_qc"].any()
