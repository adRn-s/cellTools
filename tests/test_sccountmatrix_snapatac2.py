"""`--standard snapatac2` peaks and TSS windows vs SnapATAC2 `make_peak_matrix` (paired-insertion), chr21 slice.

Tiles are covered in test_sccountmatrix_gate.py::test_snapatac2_tiles_match.
SnapATAC2 takes 'chr:start-end' feature strings with a 0-based start (BED-like); our TSS windows are 1-based inclusive.
"""

import subprocess
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
anndata = pytest.importorskip("anndata")
snap = pytest.importorskip("snapatac2")

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / ".venv/bin/scCountMatrix"
D = ROOT / "data/pbmc_granulocyte_sorted_3k"
FRAG = D / "chr21_cells.fragments.tsv.gz"
PEAKS = D / "pbmc_granulocyte_sorted_3k_atac_peaks.bed"
SIZES = ROOT / "data/reference/GRCh38.chrom.sizes"
GTF = ROOT / "data/reference/gencode.v32.annotation.gtf.gz"
LEN, FLANK = 46709983, 2000

pytestmark = pytest.mark.skipif(
    not (BIN.exists() and FRAG.exists() and SIZES.exists() and PEAKS.exists() and GTF.exists()),
    reason="binary or chr21 data missing",
)


@pytest.fixture(scope="module")
def snap_ref():
    return snap.pp.import_fragments(
        FRAG, chrom_sizes={"chr21": LEN}, file=None, sorted_by_barcode=False, min_num_fragments=1
    )


def _ours(tmp_path, *extra):
    out = tmp_path / "o.zarr"
    cmd = [str(BIN), "-i", str(FRAG), "-o", str(out), "--chrom-sizes", str(SIZES), "--contigs", "chr21"]
    subprocess.run([*cmd, "--standard", "snapatac2", "-p", "2", *extra], check=True, capture_output=True)
    return anndata.read_zarr(out)


def _same(ours, ref):
    """Entry-for-entry equality after aligning cells and features by name."""
    pos = {b: i for i, b in enumerate(ours.obs_names)}
    fpos = {v: i for i, v in enumerate(ours.var_names)}
    X = ours.X.tocsr()[[pos[b] for b in ref.obs_names]][:, [fpos[v] for v in ref.var_names]]
    return (X != ref.X[:].tocsr()).nnz


@pytest.mark.parametrize("strategy", ["paired-insertion"])
def test_peaks_match_snapatac2(tmp_path, snap_ref, strategy):
    bed = tmp_path / "peaks21.bed"
    bed.write_text("".join(ln for ln in PEAKS.read_text().splitlines(True) if ln.startswith("chr21\t")))
    ref = snap.pp.make_peak_matrix(snap_ref, peak_file=str(bed), counting_strategy=strategy)
    ours = _ours(tmp_path, "--peaks", str(bed))
    assert _same(ours, ref) == 0
    assert ours.X.sum() == ref.X[:].sum()


def test_tss_windows_match_snapatac2(tmp_path, snap_ref):
    ours = _ours(tmp_path, "--tss", str(GTF))
    # SnapATAC2 feature strings: 0-based start. Our windows: [tss - flank, tss + flank], 1-based, clipped.
    win = [f"chr21:{max(1, int(t) - FLANK) - 1}-{min(LEN, int(t) + FLANK)}" for t in ours.var["tss"]]
    ref = snap.pp.make_peak_matrix(snap_ref, use_rep=win)
    # duplicate windows collapse to one name in SnapATAC2 output; compare in window order instead
    pos = {b: i for i, b in enumerate(ours.obs_names)}
    X = ours.X.tocsr()[[pos[b] for b in ref.obs_names]]
    assert (X != ref.X[:].tocsr()).nnz == 0
