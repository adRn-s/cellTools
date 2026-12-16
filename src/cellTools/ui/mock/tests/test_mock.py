"""Tests of the mock API's own logic (it must keep the real lock semantics and the columns format)."""
import json
import struct

import pytest

from cellTools.ui.mock import data
from cellTools.ui.mock.server import App
from cellTools.ui.mock.state import Conflict, Invalid


def test_columns_header_is_aligned_and_offsets_are_inside_data():
    buf = data.encode_columns(3, [("a", "float32", [1.0, 2.0, 3.0]), ("c", "uint16", [0, 1, 2], ["x", "y", "z"]),
                                  ("m", "uint8", [1, 0, 1])])
    (hlen,) = struct.unpack_from("<I", buf)
    header = json.loads(buf[4:4 + hlen])
    assert (4 + hlen) % 4 == 0
    assert [c["offset"] % 4 for c in header["columns"]] == [0, 0, 0]
    assert header["columns"][1]["categories"] == ["x", "y", "z"]
    base = 4 + hlen
    assert struct.unpack_from("<3f", buf, base + header["columns"][0]["offset"]) == (1.0, 2.0, 3.0)


def test_qc_cells_are_the_real_sample():
    cells = data.load_cells()
    assert len(cells["total_counts"]) == 7022
    assert set(cells) == {"total_counts", "n_genes", "pct_mt", "complexity"}


def test_lock_rules_and_stale():
    app = App("in.h5", "/tmp/cs-mock-test")
    wf = app.wf
    with pytest.raises(Conflict, match="run 'qc'"):
        wf.lock("qc")
    app._finish("qc")
    wf.lock("qc")
    with pytest.raises(Conflict, match="locked"):
        wf.set("qc", {"min_genes": 300})
    app._finish("features")
    wf.lock("features")
    assert wf.reopen("qc") == ["features"]
    assert wf.doc["status"]["features"] == "stale"
    wf.set("qc", {"min_genes": 300})
    assert not wf.is_current("qc")   # "run needed"
    with pytest.raises(Invalid):
        wf.set("qc", {"min_genes": "high"})


def test_qc_run_counts_and_auto_resolution():
    app = App("in.h5", "/tmp/cs-mock-test")
    app.wf.set("qc", {"mt_prefix": "mt-"})
    app._finish("qc")
    dec = app.decisions["qc"]
    assert dec["counts"]["cells_in"] == 7022 and dec["counts"]["cells_pass"] == 6980
    assert sum(app.qc_pass) == 6980
    app.wf.set("qc", {"min_genes": "auto"})
    app._finish("qc")
    assert "min_genes" in app.wf.doc["runs"]["qc"]["resolved"]


def test_markers_pseudobulk_refuses_a_side_with_fewer_than_three_samples():
    from cellTools.ui.mock import markers

    assert markers.engines() == {"rscript": "/mock/bin/Rscript", "r": "4.5.3", "mast": "1.36.0", "edger": "4.10.7"}
    app = App("in.h5", "/tmp/cs-mock-test")
    contrasts = [{"a": ["0"], "b": ["1"]}]
    app.wf.set("markers", {"groupby": "leiden", "sample": "sample", "test": "pseudobulk", "min_cells": 10**6,
                           "contrasts": markers.normalise(contrasts)})
    with pytest.raises(Invalid, match="pseudobulk needs at least 3 samples per side"):
        markers.check_groups(app.wf.doc["markers"])
    app.wf.set("markers", {"min_cells": 1})
    markers.check_groups(app.wf.doc["markers"])
