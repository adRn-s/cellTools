"""ATAC workflow: schema defaults vs the Rust CLIs, flags, and the stage chain it builds."""
import re
import subprocess

import pytest

pytest.importorskip("pydantic")

from cellTools._bin import find_binary  # noqa: E402
from cellTools.workflow import Workflow, build, field_meta  # noqa: E402
from cellTools.workflow.modalities.atac import PHASE_MODELS, PHASES  # noqa: E402

BINARIES = {"counts": "cellCountMatrix-atac-rs", "qc": "cellQC-atac-rs", "features": "cellSpectral-atac-rs",
            "doublets": "cellDoublet-atac-rs"}


def _bin(name: str) -> str:
    try:
        return find_binary(name)
    except SystemExit:
        pytest.skip(f"{name} not found: build it or set CELLTOOLS_BIN_DIR")


def _help(binary: str) -> str:
    return subprocess.run([_bin(binary), "--help"], capture_output=True, text=True, check=True).stdout


def _help_defaults(text: str) -> dict[str, str]:
    out = {}
    for block in re.split(r"\n(?= {1,6}(?:-\w, )?--[\w-]+(?: <|\n))", text):
        head = re.match(r"\s{1,6}(?:(-\w), )?(--[\w-]+)", block)
        d = re.search(r"\[default: ([^\]]+)\]", block)
        if head and d:
            for f in head.groups():
                if f:
                    out[f] = d.group(1)
    return out


def _wf(tmp_path, doublets=False):
    wf = Workflow(modality="atac")
    wf.settings.input, wf.settings.outdir, wf.settings.seed = "frags.tsv.gz", str(tmp_path / "out"), 0
    wf.set("counts", peaks="peaks.bed", chrom_sizes="chrom.sizes")
    if doublets:
        wf.set("doublets", enabled=True)
    return wf


def test_phases_have_no_markers_and_no_tiles():
    assert PHASES == ("counts", "qc", "features", "doublets", "graph", "umap", "cluster")


@pytest.mark.parametrize("phase", sorted(BINARIES))
def test_schema_defaults_and_flags_match_cli_help(phase):
    """A default or flag changed in the Rust CLI must show up here, or the builder emits wrong commands."""
    text = _help(BINARIES[phase])
    helped = _help_defaults(text)
    checked = 0
    for name in PHASE_MODELS[phase].model_fields:
        meta = field_meta(PHASE_MODELS[phase], name)
        flag = meta["flag"]
        if not flag:
            continue
        assert re.search(rf"(?<![\w-]){re.escape(flag)}\b", text), f"{phase}.{name}: {flag} not in CLI"
        if flag in helped:
            default = meta.get("cli_default", PHASE_MODELS[phase].model_fields[name].default)
            assert str(default).lower() == helped[flag].lower(), f"{phase}.{name}: {default!r} vs {helped[flag]!r}"
            checked += 1
    assert checked >= 1 or phase == "counts"  # cellCountMatrix-atac --help prints no [default] values


def test_every_field_has_a_guide():
    for phase, model in PHASE_MODELS.items():
        for name in model.model_fields:
            assert field_meta(model, name)["guide"], f"{phase}.{name} has no help text"


def test_chain_is_counts_qc_features_then_graph_on_the_passing_cells(tmp_path):
    wf = _wf(tmp_path)
    out = tmp_path / "out"
    stages = {s.phase: s for s in build(wf)}
    assert list(stages) == ["counts", "qc", "features", "graph", "umap", "cluster"]  # doublets off
    assert stages["counts"].argv[:2] == ["cellCountMatrix-atac", "-i"] and stages["counts"].output == str(out / "01_counts.zarr")
    assert stages["qc"].copy_from == str(out / "01_counts.zarr") and stages["qc"].argv[stages["qc"].argv.index("-i") + 1] == str(out / "02_qc.zarr")
    assert stages["features"].copy_from == str(out / "02_qc.zarr")
    assert stages["graph"].argv[stages["graph"].argv.index("--use-rep") + 1] == "X_spectral"
    assert "--weights" in stages["graph"].argv and stages["graph"].argv[stages["graph"].argv.index("--weights") + 1] == "binary"
    assert stages["umap"].argv[stages["umap"].argv.index("--rep") + 1] == "X_spectral"


def test_doublets_stage_reads_the_features_store(tmp_path):
    wf = _wf(tmp_path, doublets=True)
    stages = {s.phase: s for s in build(wf)}
    dbl = stages["doublets"]
    assert dbl.argv[dbl.argv.index("-i") + 1] == str(tmp_path / "out" / "03_features.zarr")
    assert stages["graph"].copy_from == str(tmp_path / "out" / "04_doublets.zarr")


def test_tss_enrichment_gate_needs_the_gtf(tmp_path):
    wf = _wf(tmp_path)
    qc = {s.phase: s for s in build(wf, ("qc",))}["qc"]
    assert "-t" not in qc.argv and "--min-tsse" not in qc.argv  # 5 is the CLI default; no GTF, no TSS gate
    wf.set("qc", tss_gtf="genes.gtf.gz", min_tsse="auto")
    qc = {s.phase: s for s in build(wf, ("qc",))}["qc"]
    assert qc.argv[qc.argv.index("-t") + 1] == "genes.gtf.gz"
    assert qc.argv[qc.argv.index("--min-tsse") + 1] == "auto"
