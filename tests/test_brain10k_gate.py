"""Brain10k gate: cellTools RNA / ATAC / WNN clustering vs the scverse reference.

Reuses the gates in docs/benchmarks/stage_parity.py unchanged: per stage, Leiden modularity must be within
0.01 of the lowest igraph seed on our graph, and ARI vs scverse labels must reach the lowest igraph-seed ARI.
The WNN ATAC embedding differs (spectral vs TF-IDF LSI), so WNN failures are reported by stage_parity as
reference-affected and are not asserted here.

Needs data/brain10k, the sc10k reference results (../sc10k/results/A) and cellTools zarr outputs
(rna.zarr, atac.zarr, wnn.zarr) in $CELLTOOLS_WORK (a bench_pipeline.py --work/repN dir run with the default peaks features). Skips when unset or any is missing.
"""
import importlib.util
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "brain10k"
SCVERSE = ROOT.parent / "sc10k" / "results"
WORK = Path(os.environ.get("CELLTOOLS_WORK", "/nonexistent"))
BENCH = ROOT / "docs" / "benchmarks"

pytestmark = pytest.mark.skipif(
    not (
        DATA.exists()
        and (SCVERSE / "A").exists()
        and all((WORK / f).exists() for f in ("rna.zarr", "atac.zarr", "wnn.zarr"))
    ),
    reason="brain10k data, sc10k reference (../sc10k/results/A) or CELLTOOLS_WORK zarr outputs missing",
)


@pytest.fixture(scope="module")
def sp():
    # stage_parity imports bench_pipeline from its own directory.
    sys.path.insert(0, str(BENCH))
    spec = importlib.util.spec_from_file_location("stage_parity", BENCH / "stage_parity.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture
def gates(sp, monkeypatch):
    """Fresh failure lists per test; returns the module's gate() call log as (name, value, minimum)."""
    log = []
    orig = sp.gate

    def rec(name, value, minimum, ref_differs=False):
        log.append((name, float(value), float(minimum), ref_differs))
        orig(name, value, minimum, ref_differs)

    monkeypatch.setattr(sp, "gate", rec)
    monkeypatch.setattr(sp, "FAILS", [])
    monkeypatch.setattr(sp, "REF_FAILS", [])
    return log


def _ari(log, stage):
    hits = [c for c in log if c[0].startswith(f"{stage} ARI")]
    assert len(hits) == 1, f"expected one {stage} ARI gate, got {hits}"
    _, value, floor, _ = hits[0]
    return value, floor


def test_rna_gates(sp, gates):
    sp.rna(SCVERSE / "A", WORK)
    assert sp.FAILS == []
    ari, floor = _ari(gates, "RNA")
    assert ari >= floor


def test_atac_gates(sp, gates):
    sp.atac(SCVERSE / "A", WORK)
    assert sp.FAILS == []
    ari, floor = _ari(gates, "ATAC")
    assert ari >= floor


def test_wnn_gates(sp, gates):
    sp.wnn(SCVERSE / "A", WORK)
    assert sp.FAILS == []  # non-reference-affected WNN gates only; reference-affected ones are in REF_FAILS
    ari, floor = _ari(gates, "WNN")
    assert ari >= floor
