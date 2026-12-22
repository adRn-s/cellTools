"""Multiome workflow: schema defaults vs the Rust CLIs, the two-branch DAG, the joint doublet guard, and lock/reopen
across the branches."""
import re
import subprocess

import pytest

pytest.importorskip("pydantic")

from cellTools._bin import find_binary  # noqa: E402
from cellTools.workflow import Workflow, build, field_meta  # noqa: E402
from cellTools.workflow.modalities.multiome import PHASE_MODELS, PHASES  # noqa: E402

BINARIES = {"wnn": "cellWNN-rs", "doublets": "cellDoublet-multiome-rs"}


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


def _wf(tmp_path, *, rna_doublets=False, atac_doublets=False, merge=False):
    wf = Workflow(modality="multiome")
    wf.settings.input, wf.settings.outdir, wf.settings.seed = "sample.h5", str(tmp_path / "out"), 0
    wf.set("atac_counts", fragments="frags.tsv.gz", peaks="peaks.bed", chrom_sizes="chrom.sizes")
    if rna_doublets:
        wf.set("rna_doublets", enabled=True)
    if atac_doublets:
        wf.set("atac_doublets", enabled=True)
    if merge:
        wf.set("doublets", enabled=True)
    return wf


def _stages(wf, phases=None):
    return {s.phase: s for s in build(wf, phases)}


def test_phases_are_two_branches_then_the_join():
    assert PHASES == (
        "rna_qc", "rna_features", "rna_doublets", "rna_graph", "rna_umap", "rna_cluster",
        "atac_counts", "atac_qc", "atac_features", "atac_doublets", "atac_graph", "atac_umap", "atac_cluster",
        "doublets", "wnn", "umap", "cluster",
    )


@pytest.mark.parametrize("phase", sorted(BINARIES))
def test_schema_defaults_and_flags_match_cli_help(phase):
    """A default or flag changed in the Rust CLI must show up here, or the builder emits wrong commands."""
    text = _help(BINARIES[phase])
    helped = _help_defaults(text)
    for name in PHASE_MODELS[phase].model_fields:
        meta = field_meta(PHASE_MODELS[phase], name)
        flag = meta["flag"]
        if not flag:
            continue
        assert re.search(rf"(?<![\w-]){re.escape(flag)}\b", text), f"{phase}.{name}: {flag} not in CLI"
        if flag in helped:
            default = meta.get("cli_default", PHASE_MODELS[phase].model_fields[name].default)
            assert str(default).lower() == helped[flag].lower(), f"{phase}.{name}: {default!r} vs {helped[flag]!r}"


def test_every_field_has_a_guide():
    for phase, model in PHASE_MODELS.items():
        for name in model.model_fields:
            assert field_meta(model, name)["guide"], f"{phase}.{name} has no help text"


def test_both_branches_build_their_own_chain_in_their_subdirectory(tmp_path):
    wf = _wf(tmp_path)
    out = tmp_path / "out"
    stages = _stages(wf, ("rna_qc", "rna_features", "atac_counts", "atac_qc"))
    assert stages["rna_qc"].output == str(out / "rna" / "01_qc.zarr")
    assert stages["rna_features"].output == str(out / "rna" / "02_features.zarr")
    assert stages["rna_features"].argv[stages["rna_features"].argv.index("-i") + 1] == str(out / "rna" / "01_qc.zarr")
    assert stages["atac_counts"].output == str(out / "atac" / "01_counts.zarr")
    assert stages["atac_qc"].copy_from == str(out / "atac" / "01_counts.zarr")


def test_atac_counts_writes_the_gex_barcodes_from_the_h5_first(tmp_path):
    counts = _stages(_wf(tmp_path), ("atac_counts",))["atac_counts"]
    barcodes = str(tmp_path / "out" / "atac" / "00_gex_barcodes.txt")
    assert counts.argv[counts.argv.index("--barcodes") + 1] == barcodes
    assert counts.pre[-1][:4] == ["python3", "-m", "cellTools.pairing", "whitelist"]
    assert counts.pre[-1][4:] == ["--rna", "sample.h5", "-o", barcodes]


def test_an_atac_store_replaces_the_counting_and_checks_the_overlap(tmp_path):
    wf = _wf(tmp_path)
    wf.set("atac_counts", store="atac.zarr", min_overlap=0.8)
    counts = _stages(wf, ("atac_counts",))["atac_counts"]
    assert counts.argv[:4] == ["python3", "-m", "cellTools.pairing", "import-store"]
    assert "cellCountMatrix-atac" not in " ".join(counts.argv)
    wl = counts.pre[-1]
    assert wl[wl.index("--atac-store") + 1] == "atac.zarr" and wl[wl.index("--min-overlap") + 1] == "0.8"


def test_an_h5mu_is_split_before_both_branches_read_it(tmp_path):
    wf = _wf(tmp_path)
    wf.settings.input = "both.h5mu"
    stages = _stages(wf, ("rna_qc", "atac_counts"))
    prep = tmp_path / "out" / "prep"
    split = ["python3", "-m", "cellTools.pairing", "split-h5mu", "--input", "both.h5mu", "--outdir", str(prep)]
    assert split in stages["rna_qc"].pre and split in stages["atac_counts"].pre
    qc = stages["rna_qc"].argv
    assert qc[qc.index("-i") + 1] == str(prep / "rna.h5ad")
    counts = stages["atac_counts"]
    assert counts.argv[3] == "import-store" and counts.argv[counts.argv.index("--store") + 1] == str(prep / "atac.zarr")
    wf.set("atac_counts", store="other.zarr")
    with pytest.raises(ValueError, match="h5mu"):
        _stages(wf, ("atac_counts",))


def test_every_stage_makes_its_output_directory(tmp_path):
    stages = _stages(_wf(tmp_path, rna_doublets=True, atac_doublets=True, merge=True))
    for s in stages.values():
        assert ["mkdir", "-p", str(tmp_path / "out" / "doublets")] in s.pre or s.output != str(tmp_path / "out" / "doublets")
        parent = str(s.output).rsplit("/", 1)[0]
        assert ["mkdir", "-p", parent] in s.pre or parent == str(tmp_path / "out")


def test_wnn_reads_the_branches_kept_cells(tmp_path):
    out = tmp_path / "out"
    wnn = _stages(_wf(tmp_path, rna_doublets=True, atac_doublets=True), ("wnn",))["wnn"]
    assert wnn.argv[wnn.argv.index("--input1") + 1] == str(out / "rna" / "03_doublets.zarr")
    assert wnn.argv[wnn.argv.index("--input2") + 1] == str(out / "atac" / "04_doublets.zarr")
    assert wnn.argv[wnn.argv.index("--n-dims1") + 1] == "30"


def test_wnn_reads_the_joint_call_output_when_it_is_on(tmp_path):
    out = tmp_path / "out"
    wf = _wf(tmp_path, rna_doublets=True, atac_doublets=True, merge=True)
    wnn = _stages(wf, ("wnn",))["wnn"]
    assert wnn.argv[wnn.argv.index("--input1") + 1] == str(out / "doublets" / "rna.zarr")
    assert wnn.argv[wnn.argv.index("--input2") + 1] == str(out / "doublets" / "atac.zarr")


def test_joint_call_reads_each_branch_features_and_its_scores(tmp_path):
    out = tmp_path / "out"
    dbl = _stages(_wf(tmp_path, rna_doublets=True, atac_doublets=True, merge=True), ("doublets",))["doublets"]
    assert dbl.argv[dbl.argv.index("--rna-store") + 1] == str(out / "rna" / "02_features.zarr")
    assert dbl.argv[dbl.argv.index("--atac-store") + 1] == str(out / "atac" / "03_features.zarr")
    assert dbl.argv[dbl.argv.index("--rna-scores") + 1] == str(out / "rna" / "03_doublets.doublet_scores.tsv")
    assert dbl.argv[dbl.argv.index("--mode") + 1] == "any"


def test_joint_call_needs_both_branch_doublet_phases(tmp_path):
    with pytest.raises(ValueError, match="both the RNA and the ATAC doublet"):
        build(_wf(tmp_path, rna_doublets=True, merge=True), ("doublets",))


def test_skipped_branch_doublets_pass_the_features_store_through(tmp_path):
    out = tmp_path / "out"
    wnn = _stages(_wf(tmp_path), ("wnn",))["wnn"]
    assert wnn.argv[wnn.argv.index("--input1") + 1] == str(out / "rna" / "02_features.zarr")
    assert wnn.argv[wnn.argv.index("--input2") + 1] == str(out / "atac" / "03_features.zarr")


def test_cluster_is_the_wnn_leiden_on_a_copy_of_the_wnn_store(tmp_path):
    out = tmp_path / "out"
    cl = _stages(_wf(tmp_path), ("cluster",))["cluster"]
    assert cl.copy_from == str(out / "wnn" / "01_wnn.zarr")
    assert cl.argv[cl.argv.index("--graph") + 1] == "wnn_connectivities"
    assert cl.argv[cl.argv.index("--key-added") + 1] == "wnn_leiden"


def test_join_umap_reads_the_wnn_graph_not_the_cellneighbors_default(tmp_path):
    # the display UMAP reads the WNN graph's obsp/wnn_distances; the default key is absent from that store
    um = _stages(_wf(tmp_path), ("umap",))["umap"]
    assert um.argv[um.argv.index("--knn-key") + 1] == "wnn"


def test_joint_call_needs_both_branch_doublet_phases_for_wnn_too(tmp_path):
    # the WNN input depends on the joint call; a stale flag must not silently fall back to the features
    with pytest.raises(ValueError):
        build(_wf(tmp_path, merge=True), ("wnn",))


def test_lock_chain_reopen_stales_only_the_downstream_of_the_reopened_branch(tmp_path):
    wf = _wf(tmp_path, rna_doublets=True, atac_doublets=True)
    for p in ("rna_qc", "rna_features", "rna_doublets", "rna_graph", "atac_counts", "atac_qc", "atac_features",
              "atac_doublets", "atac_graph", "wnn"):
        wf.mark_run(p, str(tmp_path / "out" / p))
        wf.lock(p)
    stale = wf.reopen("rna_features")
    assert set(stale) == {"rna_doublets", "rna_graph", "wnn"}
    assert not any(p.startswith("atac_") and p in stale for p in PHASES)
    assert wf.status["atac_graph"] == "locked" and wf.status["atac_features"] == "locked"
