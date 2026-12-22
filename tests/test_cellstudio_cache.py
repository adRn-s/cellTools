"""Unit tests of the result cache: keys, storing and linking, damaged entries, eviction."""
import os
import time
from pathlib import Path

import pytest

from cellTools.ui.server import cache
from cellTools.workflow import Workflow


def _wf(tmp_path, data=b"counts"):
    wf = Workflow()
    h5 = tmp_path / "in.h5"
    h5.write_bytes(data)
    wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
    return wf


def _result(out: Path, stem="05_cluster", payload=b"x" * 100):
    """What a phase leaves: a store directory, a sidecar and a table."""
    (out / f"{stem}.zarr" / "obs").mkdir(parents=True)
    (out / f"{stem}.zarr" / "obs" / "c0").write_bytes(payload)
    (out / f"{stem}.cellCluster.decisions.json").write_text('{"resolved": {}}')
    (out / f"{stem}.tsv").write_text("a\tb\n")
    return out / f"{stem}.zarr"


def test_key_follows_parameters_input_contents_and_version(tmp_path, monkeypatch):
    wf = _wf(tmp_path)
    k = cache.key(wf, "qc", {})
    assert cache.key(wf, "qc", {}) == k
    wf.qc.min_genes = 1234
    assert cache.key(wf, "qc", {}) != k
    wf.qc.min_genes = 200
    assert cache.key(wf, "qc", {}) == k  # back to the old value: the old key

    wf.settings.input_sha256 = "ab" * 32
    fp = cache.key(wf, "qc", {})
    other = tmp_path / "copy.h5"  # the same contents elsewhere: the fingerprint counts, not the path
    other.write_bytes(b"counts")
    wf.settings.input = str(other)
    assert cache.key(wf, "qc", {}) == fp
    monkeypatch.setattr(cache, "_version", lambda name: "9.9.9")
    assert cache.key(wf, "qc", {}) != fp  # an upgrade invalidates


def test_key_without_fingerprint_notices_a_replaced_file(tmp_path):
    wf = _wf(tmp_path)
    k = cache.key(wf, "qc", {})
    time.sleep(0.01)
    Path(wf.settings.input).write_bytes(b"other counts, longer")
    assert cache.key(wf, "qc", {}) != k
    assert cache.key(wf, "cluster", {}) != cache.key(wf, "graph", {})


def test_key_changes_with_the_rust_binary(tmp_path):
    wf = _wf(tmp_path)
    exe = tmp_path / "bin" / "cellQC-rna-rs"
    exe.parent.mkdir()
    exe.write_text("#!/bin/sh\n")
    exe.chmod(0o755)
    env = {"PATH": str(exe.parent)}
    k = cache.key(wf, "qc", env)
    assert k != cache.key(wf, "qc", {})
    exe.write_text("#!/bin/sh\necho rebuilt\n")
    assert cache.key(wf, "qc", env) != k


def test_umap_key_follows_the_engine_binary(tmp_path):
    wf = _wf(tmp_path)
    wf.umap.engine = "umap-learn"
    exe = tmp_path / "bin" / "umapx"
    exe.parent.mkdir()
    exe.write_text("#!/bin/sh\n")
    exe.chmod(0o755)
    env = {"PATH": str(exe.parent)}
    learn = cache.key(wf, "umap", env)
    assert cache.key(wf, "umap", {}) == learn  # umap-learn: the umapx binary is not part of the key
    wf.umap.engine = "umapx"
    k = cache.key(wf, "umap", env)
    assert k != cache.key(wf, "umap", {})
    exe.write_text("#!/bin/sh\necho rebuilt\n")
    assert cache.key(wf, "umap", env) != k


def test_store_moves_outputs_into_the_entry_and_links_them_back(tmp_path):
    out = tmp_path / "out"
    store = _result(out)
    entry = cache.store(out, "cluster", "k1", store, limit=10**9)
    assert entry == out / "cache" / "cluster-k1"
    for name in ("05_cluster.zarr", "05_cluster.cellCluster.decisions.json", "05_cluster.tsv"):
        p = out / name
        assert p.is_symlink() and not os.path.isabs(os.readlink(p)) and p.resolve() == (entry / name).resolve()
    assert (out / "05_cluster.zarr" / "obs" / "c0").read_bytes() == b"x" * 100
    assert cache.lookup(out, "cluster", "k1") == entry
    assert cache.in_use(out) == {"cluster-k1"}


def test_detach_leaves_the_entry_untouched_when_the_tool_overwrites(tmp_path):
    out = tmp_path / "out"
    cache.store(out, "cluster", "k1", _result(out), limit=10**9)
    cache.detach(out / "05_cluster.zarr")
    assert not (out / "05_cluster.zarr").exists() and not (out / "05_cluster.tsv").exists()
    (out / "05_cluster.tsv").write_text("new\n")  # a tool writing where the link was
    assert (out / "cache" / "cluster-k1" / "05_cluster.tsv").read_text() == "a\tb\n"


def test_link_swaps_to_another_entry_and_drops_files_it_lacks(tmp_path):
    out = tmp_path / "out"
    a = cache.store(out, "cluster", "a", _result(out, payload=b"A"), limit=10**9)
    cache.detach(out / "05_cluster.zarr")
    _result(out, payload=b"B")
    (out / "05_cluster.extra.tsv").write_text("only in b")
    cache.store(out, "cluster", "b", out / "05_cluster.zarr", limit=10**9)
    assert (out / "05_cluster.extra.tsv").exists()
    cache.link(a, out / "05_cluster.zarr")
    assert (out / "05_cluster.zarr" / "obs" / "c0").read_bytes() == b"A"
    assert not (out / "05_cluster.extra.tsv").exists()


@pytest.mark.parametrize("damage", ["manifest", "file", "truncate", "missing"])
def test_a_damaged_entry_is_never_served(tmp_path, damage):
    out = tmp_path / "out"
    entry = cache.store(out, "cluster", "k1", _result(out), limit=10**9)
    if damage == "manifest":
        (entry / cache.MANIFEST).write_text("{not json")
    elif damage == "file":
        (entry / "05_cluster.zarr" / "obs" / "c0").unlink()
    elif damage == "truncate":
        (entry / "05_cluster.zarr" / "obs" / "c0").write_bytes(b"x")
    else:
        (entry / "05_cluster.tsv").unlink()
    assert cache.lookup(out, "cluster", "k1") is None
    assert not entry.exists() or damage == "manifest"  # a bad manifest leaves the entry unlisted, never read


def test_a_killed_store_leaves_no_entry(tmp_path):
    out = tmp_path / "out"
    (out / "cache" / ".tmp-cluster-k1-dead").mkdir(parents=True)
    (out / "cache" / ".tmp-cluster-k1-dead" / "05_cluster.zarr").mkdir()
    assert cache.entries(out) == [] and not cache.has(out, "cluster", "k1")
    cache.sweep_tmp(out)
    assert list((out / "cache").iterdir()) == []


def test_eviction_drops_least_recently_used_unlinked_entries(tmp_path):
    out = tmp_path / "out"
    entries = {}
    for i, k in enumerate("abc"):
        entries[k] = cache.store(out, "cluster", k, _result(out, payload=b"p" * 1000), limit=10**9)
        cache.detach(out / "05_cluster.zarr")
        os.utime(entries[k] / cache.MANIFEST, (1000 + i, 1000 + i))
    _result(out)  # a fourth result is on show but not stored
    cache.link(entries["a"], out / "05_cluster.zarr")  # 'a' is the visible one (and the oldest)
    cache.lookup(out, "cluster", "b")  # touches b: c is now the least recently used unlinked entry
    size = cache.info(out, 0)["bytes"] // 3
    freed = cache.evict(out, limit=2 * size)
    assert freed == size and not entries["c"].exists() and entries["a"].exists() and entries["b"].exists()
    cache.evict(out, limit=0)  # the visible one stays, whatever the cap
    assert entries["a"].exists() and not entries["b"].exists()
    assert cache.info(out, 0)["in_use_bytes"] == size


def test_results_shown_in_a_subfolder_are_in_use_and_survive_eviction_and_clear(tmp_path):
    """Multiome results live in <outdir>/rna, <outdir>/atac...: the cap must not delete what they link to."""
    out = tmp_path / "out"
    (out / "rna").mkdir(parents=True)
    rna = cache.store(out, "rna_features", "a", _result(out / "rna", payload=b"p" * 1000), limit=10**9)
    atac = cache.store(out, "atac_features", "b", _result(out / "atac", payload=b"q" * 1000), limit=1)
    assert rna.exists() and atac.exists()
    assert cache.in_use(out) == {"rna_features-a", "atac_features-b"}
    assert (out / "rna" / "05_cluster.zarr" / "obs" / "c0").read_bytes() == b"p" * 1000
    cache.clear(out)
    assert (out / "rna" / "05_cluster.zarr" / "obs" / "c0").read_bytes() == b"p" * 1000
    assert (out / "atac" / "05_cluster.zarr" / "obs" / "c0").read_bytes() == b"q" * 1000


def test_store_evicts_down_to_the_cap(tmp_path):
    out = tmp_path / "out"
    first = cache.store(out, "cluster", "a", _result(out, payload=b"p" * 1000), limit=10**9)
    cache.detach(out / "05_cluster.zarr")
    cache.store(out, "cluster", "b", _result(out, payload=b"q" * 1000), limit=1)
    assert not first.exists() and cache.has(out, "cluster", "b")  # the new, visible one is never the victim


def test_clear_keeps_what_is_shown_as_plain_files(tmp_path):
    out = tmp_path / "out"
    cache.store(out, "cluster", "a", _result(out, payload=b"A"), limit=10**9)
    cache.detach(out / "05_cluster.zarr")
    cache.store(out, "cluster", "b", _result(out, payload=b"B"), limit=10**9)
    assert cache.clear(out) > 0
    assert cache.entries(out) == [] and not (out / "05_cluster.zarr").is_symlink()
    assert (out / "05_cluster.zarr" / "obs" / "c0").read_bytes() == b"B"
    assert (out / "05_cluster.cellCluster.decisions.json").is_file()
