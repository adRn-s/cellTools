"""`--standard archr` tile matrix vs ArchR 1.0.3 `TileMatrix` on the chr21 slice.

Needs an R env with ArchR and BSgenome.Hsapiens.UCSC.hg38 (conda: R 4.3.3, ArchR installed with `R CMD INSTALL --no-deps`).
Set ARCHR_RSCRIPT to its Rscript, or put the env at ~/miniforge3/envs/archr. Skipped otherwise.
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
RSCRIPT = Path(os.environ.get("ARCHR_RSCRIPT", Path.home() / "miniforge3/envs/archr/bin/Rscript"))

pytestmark = pytest.mark.skipif(
    not (BIN.exists() and RSCRIPT.exists() and FRAG.exists()), reason="cellCountMatrix-atac, ArchR env or chr21 data missing"
)


@pytest.fixture(scope="module")
def archr_out(tmp_path_factory):
    out = tmp_path_factory.mktemp("archr")
    env = {**os.environ, "PATH": f"{RSCRIPT.parent}:{os.environ['PATH']}"}
    r = subprocess.run(
        [str(RSCRIPT), str(ROOT / "tests/archr/tiles.R"), str(FRAG), str(GTF), "chr21", "46709983", str(out)],
        check=False, capture_output=True, text=True, env=env,
    )
    if r.returncode:
        pytest.skip(f"ArchR run failed (env incomplete?): {r.stderr[-300:]}")
    return out


@pytest.mark.parametrize("binarize", [False, True])
def test_tiles_match_archr(archr_out, tmp_path, binarize):
    sizes = tmp_path / "c.sizes"
    sizes.write_text("chr21\t46709983\n")
    z = tmp_path / "o.zarr"
    cmd = [str(BIN), "-i", str(FRAG), "-o", str(z), "--chrom-sizes", str(sizes), "-p", "2", "--standard", "archr"]
    subprocess.run(cmd + (["--binarize"] if binarize else []), check=True, capture_output=True)
    ours = anndata.read_zarr(z)
    ref = sio.mmread(archr_out / ("tiles_bin.mtx" if binarize else "tiles_raw.mtx"), spmatrix=True).tocsr().T.tocsr()
    cells = [c.split("#")[-1] for c in (archr_out / "cells.txt").read_text().split()]
    pos = {b: i for i, b in enumerate(ours.obs_names)}
    assert set(cells) <= set(pos)
    X = ours.X.tocsr()[[pos[c] for c in cells]]
    assert X.shape == ref.shape
    assert (X != ref).nnz == 0
