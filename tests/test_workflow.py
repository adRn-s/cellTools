"""Workflow model: schema defaults vs the real CLIs, command builder, phase locking, save/load."""
import json
import re
import subprocess
from pathlib import Path

import pytest

pytest.importorskip("pydantic")
yaml = pytest.importorskip("yaml")

from cellTools._bin import find_binary  # noqa: E402
from cellTools.workflow import (  # noqa: E402
    PendingFlagError,
    PhaseLockedError,
    Workflow,
    build,
    field_meta,
    script,
)
from cellTools.workflow.schema import PHASE_MODELS  # noqa: E402

BINARIES = {"qc": "cellQC-rna-rs", "features": "cellRNA-rs", "graph": "cellNeighbors-rs",
            "cluster": "cellCluster-rs"}
MARTZLOFF_H5 = (Path(__file__).resolve().parents[1] / "data/martzloff/resources/raw_data/counts_EU056361/"
                "SCF-GFP_mouse_digest_cells/outs/filtered_feature_bc_matrix.h5")


def _help_defaults(binary: str) -> dict[str, str]:
    """flag (short and long) -> the text of `[default: X]` in the binary's --help."""
    text = subprocess.run([find_binary(binary), "--help"], capture_output=True, text=True, check=True).stdout
    out = {}
    for block in re.split(r"\n(?= {1,6}(?:-\w, )?--[\w-]+(?: <|\n))", text):
        head = re.match(r"\s{1,6}(?:(-\w), )?(--[\w-]+)", block)
        d = re.search(r"\[default: ([^\]]+)\]", block)
        if head and d:
            for f in head.groups():
                if f:
                    out[f] = d.group(1)
    return out


def _same(a, b) -> bool:
    try:
        return float(a) == float(b)
    except (TypeError, ValueError):
        return str(a) == str(b)


@pytest.mark.parametrize("phase", sorted(BINARIES))
def test_schema_defaults_match_cli_help(phase):
    """A default changed in the Rust CLI must show up here, or the builder would emit wrong commands."""
    helped = _help_defaults(BINARIES[phase])
    model = PHASE_MODELS[phase]
    checked = 0
    for name, info in model.model_fields.items():
        meta = field_meta(model, name)
        if meta.get("pending") or meta["flag"] not in helped:
            continue
        assert _same(info.default, helped[meta["flag"]]), f"{phase}.{name}: {info.default!r} vs help {helped[meta['flag']]!r}"
        checked += 1
    assert checked >= 3


def test_every_non_pending_flag_exists_in_cli():
    for phase, binary in BINARIES.items():
        text = subprocess.run([find_binary(binary), "--help"], capture_output=True, text=True, check=True).stdout
        for name in PHASE_MODELS[phase].model_fields:
            meta = field_meta(PHASE_MODELS[phase], name)
            if not meta.get("pending"):
                assert re.search(rf"(?<![\w-]){re.escape(meta['flag'])}\b", text), f"{phase}.{name}: {meta['flag']}"


def test_fields_have_guides():
    for phase, model in PHASE_MODELS.items():
        for name in model.model_fields:
            assert field_meta(model, name)["guide"], f"{phase}.{name} has no help text"


def _wf(tmp_path):
    wf = Workflow()
    wf.settings.input, wf.settings.outdir, wf.settings.seed = "in.h5", str(tmp_path / "out"), 1185267
    return wf


def test_builder_emits_only_changed_flags(tmp_path):
    wf = _wf(tmp_path)
    wf.set("qc", mt_prefix="mt-", min_genes="auto")
    wf.set("features", n_pcs=30, select_pcs="asymptote")
    wf.set("graph", n_dims="auto-asymptote")
    wf.set("cluster", resolution=0.15)
    qc, feat, graph, clu = build(wf)
    out = tmp_path / "out"
    assert qc.argv == ["cellQC-rna", "-i", "in.h5", "-o", str(out / "01_qc.zarr"), "--table", str(out / "01_qc.tsv"),
                       "--mt-prefix", "mt-", "--min-genes", "auto"]
    assert feat.argv[:5] == ["cellRNA", "-i", str(out / "01_qc.zarr"), "-o", str(out / "02_features.zarr")]
    assert feat.argv[-4:] == ["--n-pcs", "30", "--select-pcs", "asymptote"]
    assert "--seed" in feat.argv and "1185267" in feat.argv
    assert graph.copy_from == str(out / "02_features.zarr") and graph.argv[-2:] == ["--n-dims", "auto-asymptote"]
    assert clu.copy_from == str(out / "03_graph.zarr") and clu.argv[-2:] == ["--resolution", "0.15"]
    assert script(wf).count("cp -r") == 2


def test_pending_flag_is_refused(tmp_path):
    wf = _wf(tmp_path)
    wf.set("qc", max_counts=50000)
    with pytest.raises(PendingFlagError, match="max_counts"):
        build(wf)


def test_unknown_or_bad_parameters_are_rejected(tmp_path):
    wf = _wf(tmp_path)
    with pytest.raises(ValueError):
        wf.set("qc", nope=1)
    with pytest.raises(ValueError):
        wf.set("graph", method="fast")


def test_lock_reopen_and_stale(tmp_path):
    wf = _wf(tmp_path)
    with pytest.raises(ValueError, match="lock 'qc' before"):
        wf.lock("features")
    wf.lock("qc")
    wf.lock("features")
    with pytest.raises(PhaseLockedError):
        wf.set("qc", min_genes=300)
    assert wf.reopen("qc") == ["features"]
    assert wf.status["qc"] == "open" and wf.status["features"] == "stale"
    wf.set("qc", min_genes=300)  # allowed again, explicit
    assert [d.action for d in wf.decisions] == ["lock", "lock", "reopen", "set"]


@pytest.mark.parametrize("name", ["w.yaml", "w.json"])
def test_save_load_roundtrip(tmp_path, name):
    wf = _wf(tmp_path)
    wf.set("qc", min_genes="auto", max_pct_mt=10)
    wf.lock("qc")
    p = tmp_path / name
    wf.save(p)
    assert Workflow.load(p) == wf
    if name.endswith(".json"):
        assert json.loads(p.read_text())["qc"]["min_genes"] == "auto"


def test_load_rejects_unknown_keys_and_formats(tmp_path):
    p = tmp_path / "w.yaml"
    p.write_text("format: 1\nqc:\n  min_gene: 5\n")
    with pytest.raises(ValueError):
        Workflow.load(p)
    p.write_text("format: 9\n")
    with pytest.raises(ValueError, match="format 9"):
        Workflow.load(p)


def test_json_schema_carries_ui_metadata():
    schema = Workflow.model_json_schema()
    qc = schema["$defs"]["QC"]["properties"]["min_genes"]
    assert qc["flag"] == "--min-genes" and qc["recommend"]["status"] == "opt-in" and qc["guide"]


@pytest.mark.skipif(not MARTZLOFF_H5.exists(), reason="martzloff data not available")
def test_martzloff_runs_end_to_end(tmp_path):
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = str(MARTZLOFF_H5), str(tmp_path)
    wf.set("qc", mt_prefix="mt-", min_genes=300)
    wf.set("features", n_pcs=30, select_pcs="asymptote")
    wf.set("graph", n_dims="auto-asymptote", n_neighbors=12)
    wf.set("cluster", resolution=0.15)
    for st in build(wf):
        r = subprocess.run(["bash", "-c", st.shell()], check=False, capture_output=True, text=True)
        assert r.returncode == 0, f"{st.phase}: {r.stderr[-400:]}"
        assert Path(st.output).exists()
