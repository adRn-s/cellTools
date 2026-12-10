"""`--tss` windows vs ArchR 1.0.3 `addFeatureMatrix` on TSS +- 2000 bp windows (GTF `gene` records), chr21 slice.

Needs the ArchR R env (see test_cellcountmatrix_archr.py). ArchR sorts features by coordinate, so columns are matched by
window (the TSS +- flank, clipped to the contig).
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
LEN, FLANK = 46709983, 2000

pytestmark = pytest.mark.skipif(
    not (BIN.exists() and RSCRIPT.exists() and FRAG.exists()), reason="cellCountMatrix-atac, ArchR env or chr21 data missing"
)


@pytest.fixture(scope="module")
def archr_tss(tmp_path_factory):
    out = tmp_path_factory.mktemp("archr_tss")
    env = {**os.environ, "PATH": f"{RSCRIPT.parent}:{os.environ['PATH']}"}
    args = [str(RSCRIPT), str(ROOT / "tests/archr/features.R"), str(FRAG), str(GTF), "chr21", str(LEN), str(FLANK), str(out)]
    r = subprocess.run(args, check=False, capture_output=True, text=True, env=env)
    if r.returncode:
        pytest.skip(f"ArchR run failed (env incomplete?): {r.stderr[-300:]}")
    return out


@pytest.mark.parametrize("binarize", [False, True])
def test_tss_windows_match_archr(archr_tss, tmp_path, binarize):
    sizes = tmp_path / "c.sizes"
    sizes.write_text(f"chr21\t{LEN}\n")
    z = tmp_path / "o.zarr"
    cmd = [str(BIN), "-i", str(FRAG), "-o", str(z), "--chrom-sizes", str(sizes), "--tss", str(GTF), "-p", "2", "--standard", "archr"]
    subprocess.run(cmd + (["--binarize"] if binarize else []), check=True, capture_output=True)
    a = anndata.read_zarr(z)
    cpos = {b: i for i, b in enumerate(a.obs_names)}
    cells = [c.split("#")[-1] for c in (archr_tss / "tss_cells.txt").read_text().split()]
    wins = [(max(1, int(t) - FLANK), min(LEN, int(t) + FLANK)) for t in a.var["tss"]]
    order = sorted(range(len(wins)), key=lambda i: (wins[i], i))
    ref_wins = [tuple(int(v) for v in ln.split("\t")[1:]) for ln in (archr_tss / "tss_features.txt").read_text().splitlines()]
    assert [wins[i] for i in order] == ref_wins
    X = a.X.tocsr()[[cpos[c] for c in cells]][:, order]
    R = sio.mmread(archr_tss / ("tss_bin.mtx" if binarize else "tss_raw.mtx"), spmatrix=True).tocsr().T.tocsr()
    assert X.shape == R.shape
    assert (X != R).nnz == 0
