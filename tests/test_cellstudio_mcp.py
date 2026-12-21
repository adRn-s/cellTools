"""cellStudio MCP server: an in-process MCP client against a real cellStudio app (uvicorn thread) with
stub tools, the summaries as pure functions, and one run of the real chain driven only through tools."""
import asyncio
import json
import os
import socket
import threading
import time

import pytest

pytest.importorskip("mcp")
pytest.importorskip("fastapi")
pytest.importorskip("uvicorn")
pytest.importorskip("pydantic")
pytest.importorskip("yaml")
np = pytest.importorskip("numpy")

import httpx  # noqa: E402
import uvicorn  # noqa: E402
from mcp.shared.memory import create_connected_server_and_client_session  # noqa: E402
from test_cellstudio_server import _real_setup, stub_bin  # noqa: E402,F401  (the stub tools and real-tool setup)

from cellTools.ui.mcp import summaries  # noqa: E402
from cellTools.ui.mcp.client import Studio, StudioError  # noqa: E402
from cellTools.ui.mcp.server import PHASES, build_server  # noqa: E402
from cellTools.ui.server import create_app  # noqa: E402
from cellTools.ui.server.data import Column, encode_columns  # noqa: E402
from cellTools.ui.server.jobs import JobRunner  # noqa: E402
from cellTools.workflow import Workflow  # noqa: E402
from cellTools.workflow.modalities.atac import PHASES as ATAC_PHASES  # noqa: E402
from cellTools.workflow.modalities.multiome import PHASES as MULTIOME_PHASES  # noqa: E402
from cellTools.workflow.modalities.rna import PHASES as RNA_PHASES  # noqa: E402

TOOLS = {"get_session", "connect", "start_session", "get_schema", "get_state", "get_decisions", "get_log", "get_job", "set_params", "run_phase",
         "explore_cluster", "fingerprint_input", "cancel_job", "lock_phase", "reopen_phase", "qc_summary",
         "scree_summary", "cluster_sweep", "umap_summary", "doublet_summary", "markers_summary", "export_script",
         "save_workflow", "load_workflow"}


@pytest.fixture
def studio(tmp_path, stub_bin):  # noqa: F811
    """(url, workflow) of a running cellStudio on stub tools; env overrides via studio.env."""
    h5 = tmp_path / "in.h5"
    h5.write_bytes(b"not really an h5 file")
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
    env = dict(os.environ, PATH=f"{stub_bin}{os.pathsep}{os.environ['PATH']}")
    servers = []

    def start(landing=False, **extra):
        with socket.socket() as s:
            s.bind(("127.0.0.1", 0))
            port = s.getsockname()[1]
        server = uvicorn.Server(uvicorn.Config(create_app(None if landing else wf, outdir=tmp_path / "out", runner=JobRunner(env=dict(env, **extra))),
                                               host="127.0.0.1", port=port, log_level="error"))
        threading.Thread(target=server.run, daemon=True).start()
        while not server.started:
            time.sleep(0.02)
        servers.append(server)
        return f"http://127.0.0.1:{port}", wf

    yield start
    for s in servers:
        s.should_exit = True


def drive(url, fn):
    """Run ``fn(call)`` with an MCP client connected in-process to a server pointed at ``url``.
    ``call(tool, **args)`` returns the tool's data, or raises AssertionError(text) on a tool error."""
    async def main():
        server = build_server(url)
        async with create_connected_server_and_client_session(server._mcp_server) as sess:
            async def call(tool, **args):
                res = await sess.call_tool(tool, args)
                text = res.content[0].text if res.content else ""
                if res.isError:
                    raise AssertionError(text)
                sc = res.structuredContent
                return sc["result"] if sc and list(sc) == ["result"] else (sc if sc is not None else text)
            call.session = sess
            return await fn(call)
    return asyncio.run(main())


def test_session_tools_start_a_cellstudio_without_input(studio, tmp_path):
    url, _ = studio(landing=True)
    h5 = tmp_path / "in.h5"

    async def go(call):
        info = await call("get_session")
        assert info["modality"] is None and info["modalities"][0]["name"] == "rna"
        with pytest.raises(AssertionError, match="no session yet"):
            await call("get_state")
        started = await call("start_session", modality="rna", input=str(h5))
        assert started["modality"] == "rna" and "workflow" not in started
        assert (await call("get_state"))["phases"]
        with pytest.raises(AssertionError, match="already runs"):
            await call("start_session", modality="rna", input=str(h5))
    drive(url, go)


# ---- the tool surface ---------------------------------------------------------------------------
def test_tools_phases_and_compact_schema(studio):
    assert set(PHASES) == set(RNA_PHASES) | set(ATAC_PHASES) | set(MULTIOME_PHASES) | {"markers"}
    url, _ = studio()

    async def go(call):
        tools = (await call.session.list_tools()).tools
        assert {t.name for t in tools} == TOOLS and all(t.description for t in tools)
        assert (await call.session.list_resources()).resources[0].uri.unicode_string() == "cellstudio://guide"
        init = call.session.get_server_capabilities()
        assert init.tools is not None
        schema = await call("get_schema")
        qc = {f["name"]: f for f in schema["fields"]["qc"]}
        assert "auto" in qc["min_genes"]["type"] and qc["min_genes"]["guide"] and qc["min_genes"]["default"] == 200
        assert "settings" in schema["fields"] and [f["name"] for f in schema["fields"]["settings"]] == ["seed", "threads", "verbosity"]
        flags = [f for fs in schema["fields"].values() for f in fs if f.get("opt_in")]
        assert flags and all(f["recommendation"]["status"] in ("opt-in", "unvalidated", "diagnostic") for f in flags)
        assert set(await call("get_schema", phase="explore") and (await call("get_schema", phase="explore"))["fields"]) == {"explore"}
    drive(url, go)


def test_run_lock_409_and_summary(studio):
    url, wf = studio()

    async def go(call):
        st = await call("get_state")
        assert st["phases"]["qc"]["status"] == "open" and "run_phase('qc')" in st["next"]
        # a bad value is refused and changes nothing; fixed input/outdir cannot be set through the tools
        with pytest.raises(AssertionError, match="422"):
            await call("set_params", phase="qc", values={"max_pct_mt": "lots"})
        with pytest.raises(AssertionError, match="422"):
            await call("set_params", phase="settings", values={"input": "/etc/passwd"})
        assert wf.settings.input.endswith("in.h5")
        v = await call("set_params", phase="qc", values={"min_genes": 505, "max_pct_mt": 8})
        assert v["phases"]["qc"]["parameters"]["min_genes"] == 505 and not v["phases"]["qc"]["is_current"]
        with pytest.raises(AssertionError, match="run 'features' before 'graph'"):
            await call("run_phase", phase="graph")
        res = await call("run_phase", phase="qc", wait_seconds=60)
        assert res["finished"] and res["job"]["state"] == "done" and "cellQC-rna ok" in res["log_tail"]
        assert res["state"]["phases"]["qc"]["is_current"] and res["state"]["phases"]["qc"]["warnings"] == ["stub warning"]
        # the stub qc table: n_genes = 500 + i, pct_mt = i / 2, i = 0..19; gates n_genes >= 505, pct_mt < 8 keep i = 5..15
        qc = await call("qc_summary")
        assert qc["cells"] == 20 and qc["kept"] == 11 and qc["removed"] == 9 and qc["data_is_current"]
        assert qc["gates"]["min_genes"]["cells_failing"] == 5 and qc["gates"]["max_pct_mt"]["cells_failing"] == 4
        assert qc["metrics"]["n_genes"]["median"] == 509.5 and "max_counts" in qc["gates_off"]
        # lock, then every change is refused with the reason, and reopening is explicit
        locked = await call("lock_phase", phase="qc")
        assert locked["phases"]["qc"]["status"] == "locked"
        for tool, args in (("set_params", dict(phase="qc", values={"min_genes": 10})), ("run_phase", dict(phase="qc"))):
            with pytest.raises(AssertionError, match="409.*locked"):
                await call(tool, **args)
        re = await call("reopen_phase", phase="qc")
        assert re["phases"]["qc"]["status"] == "open"
        assert [d["action"] for d in (await call("get_decisions", phase="qc"))["workflow_log"]][-1] == "reopen"
        assert "plain" not in await call("save_workflow") and "--min-genes" in await call("export_script")
    drive(url, go)


def test_busy_cancel_and_failed_job(studio, tmp_path):
    url, _ = studio(STUB_MODE="sleep", STUB_PIDS=str(tmp_path / "pids"))

    async def go(call):
        res = await call("run_phase", phase="qc", wait_seconds=0)
        job = res["job"]["id"]
        assert not res["finished"] and "still" in res["note"]
        with pytest.raises(AssertionError, match=f"409.*running job: {job}"):
            await call("run_phase", phase="qc", wait_seconds=0)
        await call("cancel_job", job_id=job)
        with pytest.raises(AssertionError, match="cancelled"):
            await call("get_job", job_id=job, wait_seconds=30)
    drive(url, go)

    url, _ = studio(STUB_MODE="fail")

    async def fail(call):
        with pytest.raises(AssertionError, match=r"failed \(exit 2\)[\s\S]*boom"):
            await call("run_phase", phase="qc", wait_seconds=60)
        assert (await call("get_state"))["phases"]["qc"]["status"] == "open"
    drive(url, fail)


def test_unreachable_app_is_a_clear_error():
    async def go(call):
        with pytest.raises(AssertionError, match="cannot reach cellStudio"):
            await call("get_state")
    drive("http://127.0.0.1:9", go)



def test_connect_switches_the_target_at_runtime(studio):
    url, _ = studio(landing=True)

    async def go(call):
        with pytest.raises(AssertionError, match="cannot reach cellStudio"):
            await call("get_session")
        with pytest.raises(AssertionError, match="full address"):
            await call("connect", url="127.0.0.1:1234")
        info = await call("connect", url=url + "/")
        assert info["url"] == url and info["modality"] is None and info["build"]
        assert (await call("get_session"))["url"] == url
    drive("http://127.0.0.1:9", go)


def test_the_token_never_follows_connect(monkeypatch):
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", TOKEN)

    async def go():
        client = Studio("http://start")
        assert client._http.headers["x-proxy-token"] == TOKEN
        await client.connect("http://elsewhere:8771")
        assert "x-proxy-token" not in client._http.headers
        await client.connect("http://start/")
        assert client._http.headers["x-proxy-token"] == TOKEN
        await client.aclose()
    asyncio.run(go())

# ---- the proxy token ------------------------------------------------------------------------------
TOKEN = "s3cret-proxy-token-for-tests"


def test_proxy_token_missing_or_wrong_is_a_clear_error_and_right_one_works(studio, monkeypatch):
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", TOKEN)  # read by the app when it is created
    url, _ = studio()

    async def refused(call):
        with pytest.raises(AssertionError, match=r"HTTP 401.*CELLSTUDIO_PROXY_TOKEN") as e:
            await call("get_state")
        return str(e.value)

    monkeypatch.delenv("CELLSTUDIO_PROXY_TOKEN")
    assert "wants a proxy token" in drive(url, refused)
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", "wrong-" + TOKEN)
    msg = drive(url, refused)
    assert "was rejected" in msg and "wrong-" + TOKEN not in msg and TOKEN not in msg

    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", TOKEN)

    async def works(call):
        state = await call("get_state")
        assert "qc" in state["phases"]
        # the job polling goes through the same client, so it carries the header too
        res = await call("run_phase", phase="qc", wait_seconds=60)
        assert res["finished"]
        assert TOKEN not in json.dumps(res) and TOKEN not in json.dumps(state)
    drive(url, works)


def test_proxy_token_is_scrubbed_from_a_server_error(monkeypatch):
    monkeypatch.setenv("CELLSTUDIO_PROXY_TOKEN", TOKEN)
    seen = []

    def handler(req):
        seen.append(req.headers.get("x-proxy-token"))
        return httpx.Response(500, json={"detail": f"upstream echoed {req.headers['x-proxy-token']}"})

    async def go():
        client = Studio("http://x")
        await client._http.aclose()
        client._http = httpx.AsyncClient(base_url="http://x", transport=httpx.MockTransport(handler),
                                         headers={"X-Proxy-Token": TOKEN})
        with pytest.raises(StudioError) as e:
            await client.json("GET", "/api/workflow")
        return str(e.value)
    msg = asyncio.run(go())
    assert seen == [TOKEN] and TOKEN not in msg and "***" in msg


def test_without_the_variable_no_header_is_sent(monkeypatch):
    monkeypatch.delenv("CELLSTUDIO_PROXY_TOKEN", raising=False)
    assert "x-proxy-token" not in Studio("http://x")._http.headers


# ---- the summaries as pure functions --------------------------------------------------------------
def test_decode_matches_the_server_encoding():
    body = encode_columns([Column("x", np.arange(5, dtype=np.float32)),
                           Column("cluster", np.array([0, 1, 1, 0, 2], dtype=np.uint16), ["a", "b", "c"])])
    header, cols = summaries.decode_columns(body)
    assert header["n"] == 5 and cols["x"].tolist() == [0, 1, 2, 3, 4]
    out = summaries.umap_summary(header, {**cols, "y": cols["x"] * 2})
    assert [(c["cluster"], c["cells"]) for c in out["clusters"]] == [("a", 2), ("b", 2), ("c", 1)]
    assert out["clusters"][2]["center"] == [4.0, 8.0]


def test_qc_gates_and_mad_follow_the_ui_rules():
    rng = np.random.default_rng(1)
    counts = rng.lognormal(8, 0.5, 2000).astype(np.float32)
    cols = dict(total_counts=counts, n_genes=(counts / 3).astype(np.float32),
                pct_mt=rng.uniform(0, 30, 2000).astype(np.float32), complexity=np.full(2000, 0.9, np.float32),
                pass_qc=np.ones(2000, np.uint8))
    lg = np.log1p(counts.astype(np.float64))
    expect = float(np.expm1(np.median(lg) - 3 * 1.4826 * np.median(np.abs(lg - np.median(lg)))))
    assert summaries.mad_bound(counts, upper=False) == pytest.approx(expect)
    # max_pct_mt is strict (<), min gates are >=; an `auto` gate the run did not resolve uses the MAD estimate
    qc = dict(min_genes="auto", max_pct_mt=10, max_genes=None, min_counts=None, max_counts=None,
              min_complexity=None, min_pct_mt=None)
    out = summaries.qc_summary(cols, qc)
    ok = (cols["n_genes"] >= summaries.mad_bound(cols["n_genes"], False)) & (cols["pct_mt"] < 10)
    assert out["kept"] == int(ok.sum()) and out["gates"]["min_genes"]["source"].startswith("auto, MAD")
    out = summaries.qc_summary(cols, qc, resolved={"min_genes": 100.0})
    assert out["gates"]["min_genes"]["value"] == 100 and "resolved" in out["gates"]["min_genes"]["source"]


def test_scree_summary():
    rows = [dict(pc=i + 1, variance_ratio=0.1, cum_variance_ratio=round(0.1 * (i + 1), 2), is_elbow=i == 3,
                 jackstraw_p=None, jackstraw_stat=None, selected_jackstraw=None) for i in range(10)]
    out = summaries.scree_summary(rows, use_pcs=8)
    assert out["elbow_pc"] == 4 and out["pcs_to_reach_cumulative_variance"]["50%"] == 5
    assert out["pcs_to_reach_cumulative_variance"]["90%"] == 9 and not out["jackstraw"]["computed"]


def test_markers_summary():
    row = dict(contrast="3 vs rest", tested=9000, significant_up=40, significant_down=2, top_up=[], top_down=[])
    out = summaries.markers_summary([row], dict(name="mast", version="1.36.0"), "bh", "caveat", ["w"],
                                    dict(max_p_adj=0.05))
    assert out["test"] == "mast" and out["contrasts"] == [row] and out["warnings"] == ["w"]
    assert summaries.markers_summary([], "wilcoxon", None, None, [], {})["test"] == "wilcoxon"


# ---- the real tools, only through MCP tools ---------------------------------------------------------
def test_real_chain_qc_to_cluster_through_mcp(tmp_path):
    h5, env = _real_setup()
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = str(h5), str(tmp_path / "out")
    wf.settings.threads = 2
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    server = uvicorn.Server(uvicorn.Config(create_app(wf, runner=JobRunner(env=env)), host="127.0.0.1",
                                           port=port, log_level="error"))
    threading.Thread(target=server.run, daemon=True).start()
    while not server.started:
        time.sleep(0.02)

    async def go(call):
        await call("set_params", phase="qc", values={"mt_prefix": "MT-"})
        for phase in ("qc", "features", "graph", "cluster"):
            res = await call("run_phase", phase=phase, wait_seconds=900)
            assert res["finished"] and res["state"]["phases"][phase]["is_current"], (phase, res)
            if phase == "qc":
                qc = await call("qc_summary")
                assert qc["cells"] == 11769 and 0 < qc["kept"] < 11769 and qc["mito"]["median"] is not None
            if phase == "features":
                assert (await call("scree_summary"))["n_pcs"] >= 10
            if phase != "cluster":
                assert (await call("lock_phase", phase=phase))["phases"][phase]["status"] == "locked"
        st = await call("get_state")
        assert all(st["phases"][p]["is_current"] for p in ("qc", "features", "graph", "cluster"))
    try:
        drive(f"http://127.0.0.1:{port}", go)
    finally:
        server.should_exit = True
    assert (tmp_path / "out" / "workflow.yaml").is_file()
