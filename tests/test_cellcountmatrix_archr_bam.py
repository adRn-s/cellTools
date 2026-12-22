"""`-i <BAM>` tile counting vs ArchR 1.0.3 `createArrowFiles` (BC in the `CB` tag, proper-pair forward reads, +4/-5 offsets), chr21 slice.

Slices chr21 for the 2707 test cells out of the full 10x BAM (module fixture, pysam), runs ArchR with `nChunk = 1`
(chunks would make ArchR count reads crossing a chunk border twice), then compares the tile matrices entry-wise.

Needs the ArchR R env (see test_cellcountmatrix_archr.py) and the full possorted BAM.
"""

import os
import subprocess
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
anndata = pytest.importorskip("anndata")
pysam = pytest.importorskip("pysam")
sio = pytest.importorskip("scipy.io")

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / ".venv/bin/cellCountMatrix-atac"
D = ROOT / "data/pbmc_granulocyte_sorted_3k"
FRAG = D / "chr21_cells.fragments.tsv.gz"
BAM = D / "pbmc_granulocyte_sorted_3k_atac_possorted_bam.bam"
GTF = ROOT / "data/reference/gencode.v32.annotation.gtf.gz"
RSCRIPT = Path(os.environ.get("ARCHR_RSCRIPT", Path.home() / "miniforge3/envs/archr/bin/Rscript"))
LEN = 46709983

pytestmark = pytest.mark.skipif(
    not (BIN.exists() and RSCRIPT.exists() and BAM.exists() and FRAG.exists()),
    reason="cellCountMatrix-atac, ArchR env, or 10x data missing",
)


@pytest.fixture(scope="module")
def bam_slice(tmp_path_factory):
    out = tmp_path_factory.mktemp("bam_slice") / "chr21_cells.bam"
    import gzip
    cells = set()

    with gzip.open(FRAG, "rt") as f:
        for line in f:
            cells.add(line.split("\t")[3])
    src = pysam.AlignmentFile(str(BAM), "rb")
    with pysam.AlignmentFile(str(out), "wb", template=src) as w:
        for r in src.fetch("chr21"):
            if r.has_tag("CB") and r.get_tag("CB") in cells:
                w.write(r)
    pysam.index(str(out))
    return out


@pytest.fixture(scope="module")
def archr_bam(tmp_path_factory, bam_slice):
    out = tmp_path_factory.mktemp("archr_bam")
    env = {**os.environ, "PATH": f"{RSCRIPT.parent}:{os.environ['PATH']}"}
    args = [str(RSCRIPT), str(ROOT / "tests/archr/bam.R"), str(bam_slice), str(GTF), "chr21", str(LEN), str(out)]
    r = subprocess.run(args, check=False, capture_output=True, text=True, env=env)
    if r.returncode:
        pytest.skip(f"ArchR run failed (env incomplete?): {r.stderr[-300:]}")
    return out


@pytest.mark.parametrize("binarize", [False, True])
def test_bam_tiles_match_archr(archr_bam, bam_slice, tmp_path, binarize):
    sizes = tmp_path / "c.sizes"
    sizes.write_text(f"chr21\t{LEN}\n")
    z = tmp_path / "o.zarr"
    cmd = [str(BIN), "-i", str(bam_slice), "-o", str(z), "--chrom-sizes", str(sizes), "-p", "2", "--standard", "archr"]
    subprocess.run(cmd + (["--binarize"] if binarize else []), check=True, capture_output=True)
    a = anndata.read_zarr(z)
    cpos = {b: i for i, b in enumerate(a.obs_names)}
    cells = [c.split("#")[-1] for c in (archr_bam / "cells.txt").read_text().split()]
    X = a.X.tocsr()[[cpos[c] for c in cells]]
    R = sio.mmread(archr_bam / ("tiles_bin.mtx" if binarize else "tiles_raw.mtx"), spmatrix=True).tocsr().T.tocsr()
    assert X.shape == R.shape
    assert (X != R).nnz == 0
