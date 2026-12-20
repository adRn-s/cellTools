"""Workflow model: schema defaults vs the real CLIs, command builder, phase locking, save/load."""
import json
import os
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path

import pytest

pytest.importorskip("pydantic")
yaml = pytest.importorskip("yaml")

from cellTools._bin import find_binary  # noqa: E402
from cellTools.workflow import (  # noqa: E402
    InputMismatchError,
    PendingFlagError,
    PhaseLockedError,
    Workflow,
    build,
    build_explore,
    commands,  # noqa: E402
    field_meta,
    script,
)
from cellTools.workflow.modalities.rna import PHASE_MODELS, Contrast, Within  # noqa: E402
from cellTools.workflow.schema import ClusterExplore  # noqa: E402

BINARIES = {"qc": "cellQC-rna-rs", "features": "cellRNA-rs", "doublets": "cellDoublet-rna-rs",
            "graph": "cellNeighbors-rs", "cluster": "cellCluster-rs", "markers": "cellMarkers-rs"}
MARTZLOFF_H5 = (Path(__file__).resolve().parents[1] / "data/martzloff/resources/raw_data/counts_EU056361/"
                "SCF-GFP_mouse_digest_cells/outs/filtered_feature_bc_matrix.h5")


def _help_defaults(binary: str) -> dict[str, str]:
    """flag (short and long) -> the text of `[default: X]` in the binary's --help."""
    text = subprocess.run([_bin(binary), "--help"], capture_output=True, text=True, check=True).stdout
    out = {}
    for block in re.split(r"\n(?= {1,6}(?:-\w, )?--[\w-]+(?: <|\n))", text):
        head = re.match(r"\s{1,6}(?:(-\w), )?(--[\w-]+)", block)
        d = re.search(r"\[default: ([^\]]+)\]", block)
        if head and d:
            for f in head.groups():
                if f:
                    out[f] = d.group(1)
    return out


def _bin(name: str) -> str:
    """Path of a Rust binary, or skip the test when it is not built here (find_binary exits instead)."""
    try:
        return find_binary(name)
    except SystemExit:
        pytest.skip(f"{name} not found: build it or set CELLTOOLS_BIN_DIR")


def _same(a, b) -> bool:
    if isinstance(a, bool):
        return str(a).lower() == str(b).lower()
    try:
        return float(a) == float(b)
    except (TypeError, ValueError):
        return str(a) == str(b)


def _fields_by_tool():
    """tool phase -> [(model, field name)], following ``tool_phase`` and skipping pending/flagless ones."""
    out = {p: [] for p in BINARIES}
    for owner, model in PHASE_MODELS.items():
        for name in model.model_fields:
            meta = field_meta(model, name)
            target = meta.get("tool_phase", owner)
            if not meta.get("pending") and meta["flag"] and target in out:  # umap: Python, see below
                out[target].append((model, name))
    return out


def test_umap_flags_exist_in_its_cli_and_defaults_match():
    """The umap stage is `python -m cellTools.ui.umap`, an argparse CLI, not a Rust binary."""
    help_text = subprocess.run([sys.executable, "-m", "cellTools.ui.umap", "--help"],
                               capture_output=True, text=True, check=True).stdout
    for name in PHASE_MODELS["umap"].model_fields:
        meta = field_meta(PHASE_MODELS["umap"], name)
        if meta["flag"]:
            assert meta["flag"] in help_text, f"umap.{name}: {meta['flag']} not in the umap CLI"


def test_umap_stage_runs_on_a_copy_of_the_graph_store(tmp_path):
    wf = _wf(tmp_path)
    wf.set("umap", n_neighbors=12, min_dist=0.4, precomputed_knn=True)
    (st,) = build(wf, ("umap",))
    out = tmp_path / "out"
    assert st.copy_from == str(out / "04_graph.zarr") and st.output == str(out / "04_umap.zarr")
    assert st.argv[:3] == ["python3", "-m", "cellTools.ui.umap"] and st.argv[3] == st.output
    assert st.argv[-5:] == ["--n-neighbors", "12", "--min-dist", "0.4", "--precomputed-knn"]
    assert "--n-pcs" not in st.argv  # use_pcs unset: all PCs
    wf.set("features", use_pcs="auto-asymptote")
    argv = build(wf, ("umap",))[0].argv
    assert argv[argv.index("--n-pcs") + 1] == "auto-asymptote"  # the umap CLI reads uns/pca_n_pcs_asymptote
    assert [s.phase for s in build(wf)] == ["qc", "features", "graph", "umap", "cluster", "markers"]


@pytest.mark.parametrize("phase", sorted(BINARIES))
def test_schema_defaults_match_cli_help(phase):
    """A default changed in the Rust CLI must show up here, or the builder would emit wrong commands."""
    helped = _help_defaults(BINARIES[phase])
    checked = 0
    for model, name in _fields_by_tool()[phase]:
        flag = field_meta(model, name)["flag"]
        if flag in helped:
            default = field_meta(model, name).get("cli_default", model.model_fields[name].default)
            assert _same(default, helped[flag]), f"{phase}.{name}: {default!r} vs help {helped[flag]!r}"
            checked += 1
    assert checked >= 3


@pytest.mark.parametrize("phase", sorted(BINARIES))
def test_every_non_pending_flag_exists_in_cli(phase):
    text = subprocess.run([_bin(BINARIES[phase]), "--help"], capture_output=True, text=True,
                          check=True).stdout
    for model, name in _fields_by_tool()[phase]:
        flag = field_meta(model, name)["flag"]
        if flag in ("--sample", "--min-cells", "--design") and phase == "markers" and flag not in text:
            continue  # a binary built before the pseudobulk flags: the real-chain test covers it when present
        if flag == "--metadata" and "--metadata" not in text:
            continue  # a binary built before the metadata flag: the real-chain test covers it when present
        assert re.search(rf"(?<![\w-]){re.escape(flag)}\b", text), f"{phase}.{name}: {flag}"


def test_apply_values_are_valid_and_only_for_rules_that_can_be_applied():
    """`recommend.apply` is what the UI's 'use auto rules' button sets: valid, and never for a rule
    the benchmarks call a diagnostic or that has no data-derived rule."""
    seen = []
    for phase, model in PHASE_MODELS.items():
        for name in model.model_fields:
            rec = field_meta(model, name).get("recommend") or {}
            if "apply" in rec:
                assert rec["status"] in ("opt-in", "default", "studio-default"), f"{phase}.{name}"
                wf = Workflow()
                getattr(wf, phase).__setattr__(name, rec["apply"])  # validate_assignment
                seen.append(f"{phase}.{name}")
    assert seen == ["qc.min_genes", "features.select_pcs", "features.use_pcs", "graph.n_neighbors"]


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
    wf.set("features", n_pcs=30, select_pcs="asymptote", use_pcs="auto-asymptote")
    wf.set("cluster", resolution=0.15)
    qc, feat, graph, umap, clu, _markers = build(wf)
    assert umap.phase == "umap" and umap.copy_from == graph.output  # display only: cluster does not read it
    out = tmp_path / "out"
    assert qc.argv == ["cellQC-rna", "-i", "in.h5", "-o", str(out / "01_qc.zarr"), "--table", str(out / "01_qc.tsv"),
                       "-v", "--mt-prefix", "mt-", "--min-genes", "auto"]
    assert feat.argv[:5] == ["cellRNA", "-i", str(out / "01_qc.zarr"), "-o", str(out / "02_features.zarr")]
    assert feat.argv[-4:] == ["--n-pcs", "30", "--select-pcs", "asymptote"]
    assert "--n-dims" not in feat.argv  # use_pcs goes to cellNeighbors
    assert "--seed" in feat.argv and "1185267" in feat.argv
    assert graph.copy_from == str(out / "02_features.zarr")  # doublets off
    assert graph.output == str(out / "04_graph.zarr") and graph.argv[-2:] == ["--n-dims", "auto-asymptote"]
    assert clu.copy_from == str(out / "04_graph.zarr") and clu.argv[-2:] == ["--resolution", "0.15"]
    assert script(wf).count("cp -r") == 3  # graph, umap and cluster each keep their own store


def test_pending_flag_is_refused(tmp_path, monkeypatch):
    """No field is pending in a built phase any more, so mark one (the QC gates have landed)."""

    real = commands.field_meta
    monkeypatch.setattr(commands, "field_meta", lambda m, n: {**real(m, n), "pending": n == "max_counts"})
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


def _run(wf, phase):
    wf.mark_run(phase, output=f"{phase}.zarr", resolved={"x": 1})


def test_lock_needs_a_current_run_and_earlier_phases(tmp_path):
    wf = _wf(tmp_path)
    with pytest.raises(ValueError, match="run 'qc'"):
        wf.lock("qc")
    _run(wf, "qc")
    _run(wf, "features")
    with pytest.raises(ValueError, match="lock 'qc' before"):
        wf.lock("features")
    wf.lock("qc")
    with pytest.raises(PhaseLockedError):
        wf.set("qc", min_genes=300)
    wf.lock("features")
    assert wf.reopen("qc") == ["features"]
    assert wf.status["qc"] == "open" and wf.status["features"] == "stale"
    wf.set("qc", min_genes=300)  # explicit, and it invalidates the runs downstream
    assert not wf.is_current("qc") and not wf.is_current("features")
    with pytest.raises(ValueError, match="run 'qc'"):
        wf.lock("qc")
    _run(wf, "qc")
    wf.lock("qc")
    assert [d.action for d in wf.decisions] == [
        "run", "run", "lock", "lock", "reopen", "set", "run", "lock"]


def test_use_pcs_only_invalidates_from_the_graph_on(tmp_path):
    wf = _wf(tmp_path)
    before = {p: wf.params_hash(p) for p in ("qc", "features", "graph", "cluster")}
    wf.set("features", use_pcs=18)
    after = {p: wf.params_hash(p) for p in before}
    assert after["qc"] == before["qc"] and after["features"] == before["features"]
    assert after["graph"] != before["graph"] and after["cluster"] != before["cluster"]


def test_doublets_are_optional_and_slot_between_features_and_graph(tmp_path):
    wf = _wf(tmp_path)
    assert wf.upstream("graph") == ["features"]
    h_off = wf.params_hash("graph")
    for ph in ("qc", "features"):
        _run(wf, ph)
        wf.lock(ph)
    _run(wf, "graph")
    wf.lock("graph")  # doublets switched off: no need to lock them
    wf.set("doublets", enabled=True, expected_doublet_rate=0.08)
    assert wf.upstream("graph") == ["doublets"] and wf.params_hash("graph") != h_off
    assert not wf.is_current("graph")
    stages = {st.phase: st for st in build(wf)}
    dbl = stages["doublets"]
    out = tmp_path / "out"
    assert dbl.argv[:6] == ["cellDoublet-rna", "-i", str(out / "02_features.zarr"), "-o",
                            str(out / "03_doublets.zarr"), "-p"]
    assert dbl.argv[-2:] == ["--expected-doublet-rate", "0.08"] and "--seed" in dbl.argv
    assert stages["graph"].copy_from == str(out / "03_doublets.zarr")
    with pytest.raises(ValueError, match="lock 'doublets' before"):
        wf.lock("umap")
    assert wf.ancestors("cluster") == ["qc", "features", "doublets", "graph"]


def test_umap_is_display_only_and_does_not_gate_cluster(tmp_path):
    wf = _wf(tmp_path)
    for ph in ("qc", "features", "graph"):
        _run(wf, ph)
        wf.lock(ph)
    _run(wf, "umap")
    _run(wf, "cluster")
    wf.lock("cluster")  # umap is not locked, and does not have to be
    assert wf.reopen("umap") == []  # nothing depends on it
    assert wf.status["cluster"] == "locked"
    assert wf.reopen("graph") == ["cluster"]  # cluster does, umap was never locked


def test_copy_stage_replaces_its_store_so_the_script_can_be_rerun(tmp_path):
    src, dst = tmp_path / "src.zarr", tmp_path / "dst.zarr"
    src.mkdir()
    (src / "a").write_text("1")
    st = commands.Stage("graph", ["true"], str(dst), copy_from=str(src))
    for _ in range(2):  # the second run must not nest src.zarr inside dst.zarr
        subprocess.run(["bash", "-c", st.shell()], check=True)
    assert (dst / "a").is_file() and not (dst / "src.zarr").exists()


def test_load_drops_runs_whose_store_is_missing(tmp_path):
    wf = _wf(tmp_path)
    store = tmp_path / "out" / "01_qc.zarr"
    store.mkdir(parents=True)
    wf.mark_run("qc", str(store))
    wf.lock("qc")
    wf.mark_run("features", str(tmp_path / "out" / "02_features.zarr"))  # never written
    p = tmp_path / "w.yaml"
    wf.save(p)
    kept = Workflow.load(p, check_outputs=True)
    assert list(kept.runs) == ["qc"] and kept.status["qc"] == "locked"
    store.rmdir()
    gone = Workflow.load(p, check_outputs=True)
    assert gone.runs == {} and gone.status["qc"] == "stale" and not gone.is_current("qc")
    assert gone.decisions[-1].detail["missing_outputs"] == ["qc", "features"]
    assert Workflow.load(p).runs.keys() == {"qc", "features"}  # off by default


def test_explore_runs_on_a_copy(tmp_path):
    wf = _wf(tmp_path)
    wf.explore.cluster.resolution_max = 1.0
    wf.explore.cluster.seeds = 3
    st = build_explore(wf, "cluster")
    out = tmp_path / "out"
    assert st.copy_from == str(out / "04_graph.zarr") and st.output == str(out / "explore/cluster_sweep.zarr")
    assert st.argv[:5] == ["cellCluster", "-i", st.output, "--mode", "sweep"]
    assert ["--resolution-max", "1.0"] == st.argv[st.argv.index("--resolution-max"):][:2]
    assert ["--sweep-seeds", "3"] == st.argv[st.argv.index("--sweep-seeds"):][:2]
    assert ClusterExplore().seeds == 5
    assert not any(s.output == st.output for s in build(wf))
    with pytest.raises(ValueError):
        build_explore(wf, "qc")


def test_qc_view_stages_switch_every_gate_off(tmp_path):
    from cellTools.workflow.commands import UMAP_MODULE, build_qc_view
    from cellTools.workflow.modalities.rna import QC_VIEW_PCS
    wf = _wf(tmp_path)
    wf.set("qc", mt_prefix="mt-", min_genes=500)  # the user's own gates must not leak into the view
    qc, feat, umap = build_qc_view(wf)
    ex = str(tmp_path / "out" / "explore")
    assert qc.argv[0] == "cellQC-rna" and qc.output == f"{ex}/qc_all.zarr" and qc.extra_outputs == [f"{ex}/qc_all.tsv"]
    for flag, val in (("--min-genes", "0"), ("--max-pct-mt", "101"), ("--mt-prefix", "mt-"), ("--table", f"{ex}/qc_all.tsv")):
        assert qc.argv[qc.argv.index(flag) + 1] == val
    assert feat.argv[:5] == ["cellRNA", "-i", qc.output, "-o", f"{ex}/qc_view.zarr"]
    assert feat.argv[feat.argv.index("--n-pcs") + 1] == str(QC_VIEW_PCS)
    assert umap.argv[:len(UMAP_MODULE) + 1] == [*UMAP_MODULE, f"{ex}/qc_view.zarr"]
    assert not any(s.output.startswith(f"{tmp_path}/out/0") for s in (qc, feat, umap))
    wf.settings.outdir = ""
    with pytest.raises(ValueError):
        build_qc_view(wf)


def test_verbosity_sets_the_flag_of_every_tool(tmp_path):
    from cellTools.workflow.commands import build_qc_view
    wf = _wf(tmp_path)
    assert wf.settings.verbosity == "medium"
    wf.set("doublets", enabled=True)
    for level, flags in (("low", []), ("medium", ["-v"]), ("high", ["-vv"])):
        wf.settings.verbosity = level
        wf.settings.outdir = str(tmp_path / "out")
        for st in (*build(wf), *build_qc_view(wf)):
            if st.argv[0].startswith("cell"):
                got = [a for a in st.argv if a in ("-v", "-vv")]
                assert got == flags, (st.phase, level, st.argv)


def test_saved_file_keeps_auto_and_resolved_but_not_machine_settings(tmp_path):
    wf = _wf(tmp_path)
    wf.settings.threads, wf.settings.verbosity = 64, "high"
    wf.set("qc", min_genes="auto")
    wf.mark_run("qc", output="01_qc.zarr", resolved={"min_genes": 851.6})
    p = tmp_path / "w.yaml"
    wf.save(p)
    data = yaml.safe_load(p.read_text())
    assert "threads" not in data["settings"] and "verbosity" not in data["settings"]
    assert data["qc"]["min_genes"] == "auto" and data["runs"]["qc"]["resolved"] == {"min_genes": 851.6}
    other = Workflow.load(p, input="/elsewhere/x.h5", outdir="/elsewhere/out")
    assert other.settings.input == "/elsewhere/x.h5" and other.settings.threads == 16
    assert other.settings.verbosity == "medium"
    assert not other.is_current("qc")  # a different input: the saved run does not carry over


@pytest.mark.parametrize("name", ["w.yaml", "w.json"])
def test_save_load_roundtrip(tmp_path, name):
    wf = _wf(tmp_path)
    wf.set("qc", min_genes="auto", max_pct_mt=10)
    _run(wf, "qc")
    wf.lock("qc")
    p = tmp_path / name
    wf.save(p)
    assert Workflow.load(p) == wf
    if name.endswith(".json"):
        assert json.loads(p.read_text())["qc"]["min_genes"] == "auto"


def test_load_rejects_unknown_keys_and_formats(tmp_path):
    p = tmp_path / "w.yaml"
    p.write_text("format: 2\nqc:\n  min_gene: 5\n")
    with pytest.raises(ValueError):
        Workflow.load(p)
    p.write_text("format: 9\n")
    with pytest.raises(ValueError, match="format 9"):
        Workflow.load(p)


def test_json_schema_carries_ui_metadata():
    schema = type(Workflow()).model_json_schema()
    qc = schema["$defs"]["QC"]["properties"]["min_genes"]
    assert qc["flag"] == "--min-genes" and qc["recommend"]["status"] == "opt-in" and qc["guide"]
    assert qc["recommend"]["label"] == "available, not the default"


def test_fingerprint_follows_the_content_not_the_path(tmp_path):
    a, b, c = tmp_path / "a.h5", tmp_path / "b.h5", tmp_path / "c.h5"
    a.write_bytes(b"same data")
    b.write_bytes(b"same data")
    c.write_bytes(b"other data")
    wf = _wf(tmp_path)
    wf.settings.input = str(a)
    wf.fingerprint_input()
    assert len(wf.settings.input_sha256) == 64 and wf.settings.input_bytes == 9
    _run(wf, "qc")
    wf.save(tmp_path / "w.yaml")
    same = Workflow.load(tmp_path / "w.yaml", input=str(b))  # a copy of the same file elsewhere
    assert same.is_current("qc")
    with pytest.raises(InputMismatchError):
        Workflow.load(tmp_path / "w.yaml", input=str(c))
    a.write_bytes(b"edited")
    assert not wf.verify_input()


def test_without_fingerprint_a_changed_path_invalidates(tmp_path):
    wf = _wf(tmp_path)
    _run(wf, "qc")
    assert wf.is_current("qc")
    wf.settings.input = "other.h5"
    assert not wf.is_current("qc")


def test_auto_values_are_rederived_only_when_their_inputs_change(tmp_path):
    wf = _wf(tmp_path)
    wf.set("qc", min_genes="auto")
    wf.set("features", use_pcs="auto-asymptote")
    wf.set("cluster", resolution="auto")
    wf.mark_run("qc", "qc.zarr", resolved={"min_genes": 851.6})
    wf.mark_run("features", "f.zarr")
    wf.mark_run("graph", "g.zarr", resolved={"use_pcs": 20})
    wf.mark_run("cluster", "c.zarr", resolved={"resolution": 0.8})
    wf.set("cluster", unweighted=True)  # a downstream edit leaves qc's auto alone
    assert wf.is_current("qc") and wf.is_current("graph") and not wf.is_current("cluster")
    wf.mark_run("cluster", "c.zarr", resolved={"resolution": 0.8})
    wf.set("features", use_pcs="auto-elbow")  # an upstream edit re-derives the auto after it
    assert wf.is_current("qc") and wf.is_current("features")
    assert not wf.is_current("graph") and not wf.is_current("cluster")


@pytest.mark.skipif(not MARTZLOFF_H5.exists(), reason="martzloff data not available")
def test_martzloff_runs_end_to_end(tmp_path):
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = str(MARTZLOFF_H5), str(tmp_path)
    wf.set("qc", mt_prefix="mt-", min_genes=300)
    wf.set("features", n_pcs=30, select_pcs="asymptote")
    wf.set("features", use_pcs="auto-asymptote")
    wf.set("graph", n_neighbors=12)
    wf.set("umap", n_neighbors=12)  # umapx lays out the graph: k=12 non-self neighbours cannot feed UMAP's default 15
    wf.set("cluster", resolution=0.15)
    for st in build(wf):
        r = subprocess.run(["bash", "-c", st.shell(python=shlex.quote(sys.executable))], check=False, capture_output=True, text=True)
        assert r.returncode == 0, f"{st.phase}: {r.stderr[-400:]}"
        assert Path(st.output).exists()


def test_within_command_string_is_exact_and_escapes_separators(tmp_path):
    wf = _wf(tmp_path)
    wf.set("markers", groupby="leiden", metadata="meta.tsv", contrasts=[
        Contrast(a=["0", "1"], b=["2"], within=Within(column="batch", ids=["b1", "b,2"])),
        Contrast(a=["x:y"], b="rest", within=Within(column="a@b=c", ids=["1"]))])
    markers = build(wf, ("markers",))[0]
    contrasts = [markers.argv[i + 1] for i, x in enumerate(markers.argv) if x == "--contrast"]
    assert contrasts == ["0,1:2@batch=b1,b\\,2", "x\\:y:rest@a\\@b\\=c=1"]
    assert markers.argv[markers.argv.index("--metadata") + 1] == str(Path("meta.tsv").resolve())
    assert markers.argv[markers.argv.index("--groupby") + 1] == "leiden"


def test_within_yaml_round_trip(tmp_path):
    wf = _wf(tmp_path)
    wf.set("markers", metadata="meta.tsv", contrasts=[
        Contrast(a=["0"], b=["1"], within=Within(column="batch", ids=["b1", "b2"]))])
    p = tmp_path / "w.yaml"
    wf.save(p)
    again = Workflow.load(p)
    assert again.markers.contrasts[0].within == Within(column="batch", ids=["b1", "b2"])
    assert again.markers.metadata == "meta.tsv"
    assert wf.params_hash("markers") == again.params_hash("markers")


def test_metadata_hash_flips_on_content_only(tmp_path):
    wf = _wf(tmp_path)
    meta = tmp_path / "meta.tsv"
    meta.write_text("barcode\tbatch\nc0\tb1\n")
    wf.set("markers", groupby="leiden", metadata=str(meta))
    h = wf.params_hash("markers")
    os.utime(meta, (time.time() + 60, time.time() + 60))  # touched, same content
    assert wf.params_hash("markers") == h
    meta.write_text("barcode\tbatch\nc0\tb2\n")  # same size, different content
    os.utime(meta, (time.time() + 120, time.time() + 120))  # an mtime no earlier hash saw: the fingerprint cache is keyed on it
    assert wf.params_hash("markers") != h


def test_metadata_hash_flips_when_mtime_is_restored(tmp_path, monkeypatch):
    from cellTools.workflow import state

    monkeypatch.setattr(state, "_HASH_ALWAYS_BYTES", 0)  # exercise the stat-keyed cache used for large files
    wf = _wf(tmp_path)
    meta = tmp_path / "meta.tsv"
    meta.write_text("barcode\tbatch\nc0\tb1\n")
    st = meta.stat()
    wf.set("markers", groupby="leiden", metadata=str(meta))
    h = wf.params_hash("markers")
    meta.write_text("barcode\tbatch\nc0\tb2\n")  # same size, different content
    os.utime(meta, ns=(st.st_atime_ns, st.st_mtime_ns))  # mtime restored (cp -p, rsync -t, tar x)
    while meta.stat().st_ctime_ns == st.st_ctime_ns:  # ctime must have moved past the first write's tick
        os.utime(meta, ns=(st.st_atime_ns, st.st_mtime_ns))
    assert wf.params_hash("markers") != h


def test_small_metadata_is_hashed_not_served_from_the_stat_cache(tmp_path, monkeypatch):
    from cellTools.workflow import state

    monkeypatch.setattr(state, "_fingerprint_cached", lambda *a: ("stale", 0))  # what a same-tick stat key serves after a rewrite
    wf = _wf(tmp_path)
    meta = tmp_path / "meta.tsv"
    meta.write_text("barcode\tbatch\nc0\tb1\n")
    wf.set("markers", groupby="leiden", metadata=str(meta))
    h = wf.params_hash("markers")
    meta.write_text("barcode\tbatch\nc0\tb2\n")  # same size, different content
    assert wf.params_hash("markers") != h


def test_metadata_is_not_passed_when_unset(tmp_path):
    wf = _wf(tmp_path)
    wf.set("markers", groupby="leiden")
    argv = build(wf, ("markers",))[0].argv
    assert "--metadata" not in argv and argv[argv.index("--groupby") + 1] == "leiden"


def test_pseudobulk_flags_only_when_selected(tmp_path):
    wf = _wf(tmp_path)
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0"], b=["1"])])
    argv = build(wf, ("markers",))[0].argv
    assert not {"--test", "--sample", "--min-cells", "--design"} & set(argv)
    wf.set("markers", sample="sample", test="pseudobulk", min_cells=5, design="group")
    argv = build(wf, ("markers",))[0].argv
    assert argv[argv.index("--test") + 1] == "pseudobulk"
    assert argv[argv.index("--sample") + 1] == "sample"
    assert argv[argv.index("--min-cells") + 1] == "5"
    assert argv[argv.index("--design") + 1] == "group"


def test_pseudobulk_hash_follows_test_and_sample(tmp_path):
    wf = _wf(tmp_path)
    wf.set("markers", groupby="leiden", contrasts=[Contrast(a=["0"], b=["1"])])
    h_wilcoxon = wf.params_hash("markers")
    wf.set("markers", sample="sample")  # not passed to the wilcoxon tool: same hash
    assert wf.params_hash("markers") == h_wilcoxon
    wf.set("markers", test="pseudobulk", sample="sample")
    h_pseudo = wf.params_hash("markers")
    assert h_pseudo != h_wilcoxon
    wf.set("markers", sample="batch")
    assert wf.params_hash("markers") != h_pseudo


def test_pseudobulk_needs_sample(tmp_path):
    wf = _wf(tmp_path)
    with pytest.raises(ValueError, match="pseudobulk needs sample"):
        wf.set("markers", test="pseudobulk")


def test_script_runs_python_steps_with_the_picked_interpreter(tmp_path):
    """The export finds a python with cellTools itself: CELLTOOLS_PYTHON wins, a bad candidate is skipped."""
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = "/x/in.h5", str(tmp_path / "out")
    text = script(wf)
    assert '"$PY" -m cellTools.ui.umap' in text and "python3 -m" not in text
    head = text[: text.index("mkdir -p")]
    fake = tmp_path / "fakepy"
    fake.write_text("#!/bin/sh\nexit 0\n")
    fake.chmod(0o755)
    run = lambda env: subprocess.run(  # noqa: E731
        ["bash", "-c", head + 'echo "$PY"'], capture_output=True, text=True, check=False,
        env={"PATH": "/usr/bin:/bin", **env})
    assert run({"CELLTOOLS_PYTHON": str(fake)}).stdout.strip() == str(fake)
    # a venv without cellTools is skipped; the exporter's interpreter (this one) imports it
    bad = tmp_path / "venv" / "bin"
    bad.mkdir(parents=True)
    (bad / "python").write_text("#!/bin/sh\nexit 1\n")
    (bad / "python").chmod(0o755)
    assert run({"VIRTUAL_ENV": str(tmp_path / "venv")}).stdout.strip() == sys.executable
