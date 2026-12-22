"""`--peaks` matrix vs ArchR 1.0.3 `PeakMatrix` (from our peaks BED) on the chr21 slice.

Needs the ArchR R env (see test_cellcountmatrix_archr.py). Features are matched by name (`chrom:start-end`).
ArchR's `addPeakMatrix` caps each cell-peak count at `ceiling = 4` by default; we do not cap, so the default
ArchR matrix equals `min(ours, 4)`, and with `ceiling = 1e9` it equals ours exactly.
"""

import os
import subprocess
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
anndata = pytest.importorskip("anndata")
sio = pytest.importorskip("scipy.io")

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / ".venv/bin/cellCountMatrix-atac"
FRAG = ROOT / "data/pbmc_granulocyte_sorted_3k/chr21_cells.fragments.tsv.gz"
GTF = ROOT / "data/reference/gencode.v32.annotation.gtf.gz"
PEAKS = ROOT / "data/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_atac_peaks.bed"
RSCRIPT = Path(os.environ.get("ARCHR_RSCRIPT", Path.home() / "miniforge3/envs/archr/bin/Rscript"))

pytestmark = pytest.mark.skipif(
    not (BIN.exists() and RSCRIPT.exists() and FRAG.exists()), reason="cellCountMatrix-atac, ArchR env or chr21 data missing"
)


@pytest.fixture(scope="module")
def archr_peaks(tmp_path_factory):
    out = tmp_path_factory.mktemp("archr_peaks")
    env = {**os.environ, "PATH": f"{RSCRIPT.parent}:{os.environ['PATH']}"}
    args = [str(RSCRIPT), str(ROOT / "tests/archr/peaks.R"), str(FRAG), str(GTF), str(PEAKS), "chr21", "46709983", str(out)]
    r = subprocess.run(args, check=False, capture_output=True, text=True, env=env)
    if r.returncode:
        pytest.skip(f"ArchR peaks run failed (env incomplete?): {r.stderr[-300:]}")
    return out


def _ours(tmp_path, archr_peaks, binarize):
    sizes = tmp_path / "c.sizes"
    sizes.write_text("chr21\t46709983\n")
    z = tmp_path / "o.zarr"
    cmd = [str(BIN), "-i", str(FRAG), "-o", str(z), "--chrom-sizes", str(sizes), "--peaks", str(PEAKS), "-p", "2", "--standard", "archr"]
    subprocess.run(cmd + (["--binarize"] if binarize else []), check=True, capture_output=True)
    a = anndata.read_zarr(z)
    cells = [c.split("#")[-1] for c in (archr_peaks / "peaks_cells.txt").read_text().split()]
    lines = (archr_peaks / "peaks_features.txt").read_text().splitlines()
    feats = [ln.replace("\t", ":", 1).replace("\t", "-") for ln in lines]
    cpos = {b: i for i, b in enumerate(a.obs_names)}
    fpos = {f: i for i, f in enumerate(a.var_names)}
    return a.X.tocsr()[[cpos[c] for c in cells]][:, [fpos[f] for f in feats]].copy()


def _ref(archr_peaks, name):
    return sio.mmread(archr_peaks / name, spmatrix=True).tocsr().T.tocsr()


def test_peaks_uncapped_equal_archr(archr_peaks, tmp_path):
    X, R = _ours(tmp_path, archr_peaks, False), _ref(archr_peaks, "peaks_uncapped.mtx")
    assert X.shape == R.shape
    assert (X != R).nnz == 0


def test_peaks_default_ceiling_is_cap_at_4(archr_peaks, tmp_path):
    X, R = _ours(tmp_path, archr_peaks, False), _ref(archr_peaks, "peaks_raw.mtx")
    assert X.max() > 4  # the cap matters on this data
    X.data = np.minimum(X.data, 4)
    assert (X != R).nnz == 0


def test_peaks_binarized_equal_archr(archr_peaks, tmp_path):
    X, R = _ours(tmp_path, archr_peaks, True), _ref(archr_peaks, "peaks_bin.mtx")
    assert (X != R).nnz == 0
