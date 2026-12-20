"""cellStudio MCP server: tools that drive a running cellStudio through its HTTP API.

The server keeps no analysis state: the UI and the agent share the session held by cellStudio, so
what the agent does shows up in the browser. It adds only what an agent needs on top of the API:
a compact schema, a compact state, waiting for jobs, and summaries of the plot data.
"""
from __future__ import annotations

import argparse
import os
from collections.abc import AsyncIterator
from contextlib import asynccontextmanager
from typing import Annotated, Any, Literal

import anyio
from mcp.server.fastmcp import FastMCP
from mcp.types import ToolAnnotations
from pydantic import Field

from cellTools.ui.mcp import summaries
from cellTools.ui.mcp.client import DEFAULT_URL, TERMINAL, Studio, StudioError
from cellTools.ui.mcp.guide import INSTRUCTIONS, PROMPT

# Kept in step with the phases of every modality (cellTools.workflow.modalities.*.PHASES) by a test; this package
# does not import the workflow models. A phase name may belong to several modalities.
PHASES = ("counts", "qc", "features", "doublets", "graph", "umap", "cluster", "markers",
          "rna_qc", "rna_features", "rna_doublets", "rna_graph", "rna_umap", "rna_cluster", "atac_counts",
          "atac_qc", "atac_features", "atac_doublets", "atac_graph", "atac_umap", "atac_cluster", "wnn")
Phase = Literal[PHASES]
ParamTarget = Literal[PHASES + ("explore", "settings")]
Wait = Annotated[int, Field(ge=0, le=3600, description="seconds to wait for the job to finish")]

READ = ToolAnnotations(readOnlyHint=True, idempotentHint=True, openWorldHint=False)
WRITE = ToolAnnotations(readOnlyHint=False, destructiveHint=False, openWorldHint=False)
DESTRUCTIVE = ToolAnnotations(readOnlyHint=False, destructiveHint=True, openWorldHint=False)

# Model name of each parameter target in the JSON schema served by /api/schema.
_DEFS = {"qc": "QC", "features": "Features", "doublets": "Doublets", "graph": "Graph", "umap": "Umap",
         "cluster": "Cluster", "explore.cluster": "ClusterExplore", "markers": "Markers", "settings": "Settings"}
_OPT_IN = ("opt-in", "unvalidated", "diagnostic")  # an auto rule exists but is not the default


# ---- compact views ---------------------------------------------------------------------------
def _type_of(p: dict[str, Any]) -> str:
    if "$ref" in p:
        return p["$ref"].rsplit("/", 1)[-1]
    if "anyOf" in p:
        parts: list[str] = []
        for q in p["anyOf"]:
            t = _type_of(q)
            if t not in parts and not (t == "number" and "integer" in parts):
                parts.append(t)
        return " | ".join(parts).replace("integer | number", "number")
    if "const" in p:
        return repr(p["const"]).replace("'", '"')
    if "enum" in p:
        return " | ".join(f'"{v}"' if isinstance(v, str) else str(v) for v in p["enum"])
    t = p.get("type", "any")
    bounds = "".join(f" {sym}{p[k]}" for k, sym in (("minimum", ">="), ("exclusiveMinimum", ">"),
                                                    ("maximum", "<="), ("exclusiveMaximum", "<")) if k in p)
    return t + (f" ({bounds.strip()})" if bounds else "")


def compact_schema(raw: dict[str, Any], phase: str | None = None, advanced: bool = False) -> dict[str, Any]:
    """The fields of /api/schema, one short entry each; ``advanced`` also lists the advanced ones."""
    defs = raw["schema"].get("$defs", {})
    labels = raw["status_labels"]
    editable = set(raw["editable_settings"])
    out: dict[str, Any] = {}
    hidden = 0
    for key, fields in raw["fields"].items():
        target = "explore" if key == "explore.cluster" else key
        if phase and target != phase:
            continue
        props = defs.get(_DEFS[key], {}).get("properties", {})
        rows = []
        for f in fields:
            if key == "settings" and f["name"] not in editable:
                continue  # input and outdir are fixed by how cellStudio was started
            if f.get("advanced") and not advanced:
                hidden += 1
                continue
            row: dict[str, Any] = dict(name=f["name"], type=_type_of(props.get(f["name"], {})), default=f["default"],
                                       guide=f["guide"])
            if f.get("cli_default") is not None:
                row["tool_default"] = f["cli_default"]
            if f.get("tool_phase"):
                row["acts_on_phase"] = f["tool_phase"]
            if f.get("pending"):
                row["pending"] = "not available yet: the tool has no such flag"
            if f.get("advanced"):
                row["advanced"] = True
            rec = f.get("recommend")
            if rec:
                row["recommendation"] = {k: rec[k] for k in ("status", "label", "rule", "apply", "doc") if k in rec}
                row["opt_in"] = rec["status"] in _OPT_IN
            rows.append(row)
        out[target] = rows
    res: dict[str, Any] = dict(phases=raw["phases"], fields=out, status_labels=labels)
    if hidden:
        res["advanced_hidden"] = f"{hidden} advanced fields not listed; pass advanced=true"
    res["notes"] = ["set_params target 'explore' = the diagnostic resolution sweep parameters; 'settings' = seed (an integer, or 'random' to draw one; the integer drawn is stored), threads, verbosity",
                    "opt_in: an auto rule exists but is not the default (opt-in, unvalidated or diagnostic status)"]
    return res


def state_view(st: dict[str, Any], phase: str | None = None, parameters: bool = True) -> dict[str, Any]:
    """The /api/workflow document without the bulk (full tool decisions, whole log, tool versions)."""
    phases: dict[str, Any] = {}
    for p in ([phase] if phase else list(st["status"])):
        run = st["runs"].get(p)
        v: dict[str, Any] = dict(status=st["status"][p], active=st["active"][p], is_current=st["is_current"][p],
                                 ran=run is not None, finished=run["finished"] if run else None,
                                 resolved=run["resolved"] if run else {}, warnings=st["warnings"].get(p, []))
        if parameters:
            v["parameters"] = st["parameters"][p]
        phases[p] = v
    s = st["settings"]
    return dict(
        input=dict(path=s["input"], readable_and_matches_fingerprint=st["input_ok"],
                   sha256=s["input_sha256"] or None, bytes=s["input_bytes"] or None),
        outdir=s["outdir"], settings=dict(seed=s["seed"], threads=s["threads"], verbosity=s["verbosity"]), explore=st["explore"],
        running_job=st["running_job"], next=_next_step(st), phases=phases,
        recent_decisions=st["decisions"][-5:])


def _next_step(st: dict[str, Any]) -> str:
    if st["running_job"]:
        return f"job {st['running_job']} is running: get_job(wait_seconds=...)"
    for p in st["status"]:
        if p == "umap" or not st["active"][p] or st["status"][p] == "locked":
            continue
        if p not in st["runs"]:
            return f"run_phase('{p}') (never run)"
        if not st["is_current"][p]:
            return f"run_phase('{p}') (parameters or an upstream phase changed since its last run)"
        return f"review the '{p}' output, then lock_phase('{p}') if the analysis should go on from it"
    return "every phase that matters is locked (umap is display only)"


async def _tail(studio: Studio, info: dict[str, Any], lines: int) -> list[str]:
    if info["state"] in TERMINAL:
        return await studio.job_log(info["id"], lines)
    if info.get("phase"):  # a running job: the phase log file is line-buffered
        try:
            return (await studio.text("GET", f"/api/phases/{info['phase']}/log")).splitlines()[-lines:]
        except StudioError:
            return []
    return []


async def _wait(studio: Studio, job_id: str, seconds: int) -> dict[str, Any]:
    deadline = anyio.current_time() + seconds
    while True:
        info = await studio.json("GET", f"/api/jobs/{job_id}")
        left = deadline - anyio.current_time()
        if info["state"] in TERMINAL or left <= 0:
            return info
        await anyio.sleep(min(0.5, left))


async def _report(studio: Studio, info: dict[str, Any], seconds: int, lines: int = 20) -> dict[str, Any]:
    log = await _tail(studio, info, lines)
    if info["state"] in ("failed", "cancelled"):
        raise StudioError(f"job {info['id']} {info['state']} (exit {info.get('exit')}); last log lines:\n" + "\n".join(log))
    out: dict[str, Any] = dict(job=info, finished=info["state"] in TERMINAL, log_tail=log)
    if not out["finished"]:
        out["note"] = (f"still {info['state']} after {seconds}s; it keeps going: get_job('{info['id']}', wait_seconds=N) "
                       "to wait more, or cancel_job")
    else:
        st = await studio.json("GET", "/api/workflow")
        out["state"] = state_view(st, info.get("phase"), parameters=False)
    return out


# ---- the server -------------------------------------------------------------------------------
def build_server(url: str = DEFAULT_URL, host: str = "127.0.0.1", port: int = 8766) -> FastMCP:
    studio = Studio(url)

    @asynccontextmanager
    async def lifespan(_: FastMCP) -> AsyncIterator[None]:
        try:
            yield
        finally:
            await studio.aclose()

    mcp = FastMCP("cellStudio", instructions=INSTRUCTIONS, host=host, port=port, lifespan=lifespan)

    @mcp.resource("cellstudio://guide", mime_type="text/plain", description="How to operate cellStudio")
    def guide() -> str:
        return INSTRUCTIONS

    @mcp.prompt(name="operate_cellstudio", description="Start operating cellStudio with the user")
    def operate() -> str:
        return PROMPT

    # ---- reading the app ----
    @mcp.tool(annotations=READ)
    async def get_session() -> dict[str, Any]:
        """The modality of the running cellStudio (null until someone picks it on the landing screen) and the
        modalities on offer, each with the kind of input file it takes, its build (git commit) and the
        address this server talks to (url). Use start_session when the modality is null."""
        return dict(await studio.json("GET", "/api/session"), url=studio.base_url)

    @mcp.tool(annotations=WRITE)
    async def connect(url: str) -> dict[str, Any]:
        """Operate the cellStudio at url from now on, e.g. the one you started from your worktree with
        `cellStudio --dev --port <free port> --outdir <dir>` (url http://127.0.0.1:<port>). Returns its
        session, like get_session. The proxy token, if any, goes only to the address this server started with."""
        await studio.connect(url)
        return await get_session()

    @mcp.tool(annotations=WRITE)
    async def start_session(modality: str, input: str) -> dict[str, Any]:
        """Pick the modality and the input file (a path on the server) of a cellStudio that started without
        --input. Works once per cellStudio run: it is an error when a workflow exists already."""
        info = await studio.json("POST", "/api/session", json=dict(modality=modality, input=input))
        info.pop("workflow", None)
        return info

    @mcp.tool(annotations=READ)
    async def get_schema(phase: ParamTarget | None = None, advanced: bool = False) -> dict[str, Any]:
        """The parameters you can set: per field its type, default, guide text, the recommendation label
        (what the benchmarks say about its auto rule) and opt_in (an auto rule exists but is not the default).
        phase narrows to one target ('explore' = the resolution sweep, 'settings' = seed/threads/verbosity);
        advanced=true lists the advanced fields too."""
        return compact_schema(await studio.json("GET", "/api/schema"), phase, advanced)

    @mcp.tool(annotations=READ)
    async def get_state(phase: Phase | None = None) -> dict[str, Any]:
        """Where the analysis stands: per phase its status (open/locked/stale), is_current (the last run
        used the current parameters and upstream), parameters, values the tools resolved 'auto' to, warnings;
        the input and its fingerprint check, a running job, the next suggested step, the last decisions."""
        return state_view(await studio.json("GET", "/api/workflow"), phase)

    @mcp.tool(annotations=READ)
    async def get_decisions(phase: Phase) -> dict[str, Any]:
        """What the tool of this phase decided in its last run (decisions.json: resolved values, counts,
        diagnostics, warnings) and the workflow's own log (set/run/lock/reopen) for the phase."""
        try:
            tool = await studio.json("GET", f"/api/data/{phase}/decisions")
        except StudioError as e:
            tool = dict(unavailable=str(e))
        st = await studio.json("GET", "/api/workflow")
        return dict(tool_decisions=tool, workflow_log=[d for d in st["decisions"] if d["phase"] == phase])

    @mcp.tool(annotations=READ)
    async def get_log(phase: Phase, lines: Annotated[int, Field(ge=1, le=500)] = 50) -> str:
        """The last lines of the phase's latest run log (also while it runs)."""
        return "\n".join((await studio.text("GET", f"/api/phases/{phase}/log")).splitlines()[-lines:])

    @mcp.tool(annotations=READ)
    async def get_job(job_id: str, wait_seconds: Wait = 0, log_lines: int = 20) -> dict[str, Any]:
        """Status of a job (queued/running/done/failed/cancelled) and its last log lines; with wait_seconds
        it waits for the job to end. A failed or cancelled job is returned as an error with the log."""
        return await _report(studio, await _wait(studio, job_id, wait_seconds), wait_seconds, log_lines)

    # ---- changing the analysis ----
    @mcp.tool(annotations=WRITE)
    async def set_params(phase: ParamTarget, values: dict[str, Any]) -> dict[str, Any]:
        """Set parameters of an open phase, e.g. phase='qc', values={'max_pct_mt': 8, 'min_genes': 'auto'}.
        Same checks as the UI: unknown or invalid values are a 422 and change nothing; a locked phase (409)
        must be reopened first. Changing a parameter makes that phase's run and everything after it not
        current; run_phase again. Returns the phase state."""
        st = await studio.json("PUT", "/api/workflow/params", json=dict(phase=phase, values=values))
        return state_view(st, phase if phase in PHASES else None)

    @mcp.tool(annotations=WRITE)
    async def run_phase(phase: Phase, wait_seconds: Wait = 900) -> dict[str, Any]:
        """Run a phase with its current parameters. Waits up to wait_seconds for the job: returns the job,
        the last log lines and the new phase state (resolved values, warnings). If it is still running
        then, it keeps running: use get_job(job_id, wait_seconds) or cancel_job. A failed job is an error
        with the log. 409 when the phase is locked or off, an upstream phase has not run, or another
        job runs."""
        info = await studio.json("POST", f"/api/phases/{phase}/run")
        return await _report(studio, await _wait(studio, info["id"], wait_seconds), wait_seconds)

    @mcp.tool(annotations=WRITE)
    async def explore_cluster(wait_seconds: Wait = 900) -> dict[str, Any]:
        """Run the diagnostic resolution sweep of the cluster phase (parameters: set_params 'explore').
        It never changes the analysis; read the table with cluster_sweep. Needs the graph run first."""
        info = await studio.json("POST", "/api/phases/cluster/explore")
        return await _report(studio, await _wait(studio, info["id"], wait_seconds), wait_seconds)

    @mcp.tool(annotations=WRITE)
    async def fingerprint_input(wait_seconds: Wait = 300) -> dict[str, Any]:
        """Hash the input file's contents once (sha256) so a saved workflow can check it starts from the
        same data. Later runs refuse an input that differs from the fingerprint."""
        info = await studio.json("POST", "/api/input/fingerprint")
        return await _report(studio, await _wait(studio, info["id"], wait_seconds), wait_seconds)

    @mcp.tool(annotations=DESTRUCTIVE)
    async def cancel_job(job_id: str) -> dict[str, Any]:
        """Stop a running job (SIGTERM, then SIGKILL after a grace period). 409 if it already ended."""
        return await studio.json("POST", f"/api/jobs/{job_id}/cancel")

    @mcp.tool(annotations=WRITE)
    async def lock_phase(phase: Phase) -> dict[str, Any]:
        """Lock a phase: read-only, and the input of what follows. Only after a run with its current
        parameters (409 otherwise). Locking is the user's decision: do it when asked or when the task says so."""
        return state_view(await studio.json("POST", f"/api/phases/{phase}/lock"), parameters=False)

    @mcp.tool(annotations=DESTRUCTIVE)
    async def reopen_phase(phase: Phase) -> dict[str, Any]:
        """Reopen a locked phase for editing. Every later phase becomes stale and the action is written to
        the decision log. Do not reopen a phase the user locked without asking them."""
        return state_view(await studio.json("POST", f"/api/phases/{phase}/reopen"), parameters=False)

    # ---- summaries of the plot data (no raw arrays) ----
    @mcp.tool(annotations=READ)
    async def qc_summary() -> dict[str, Any]:
        """QC at a glance, from the last qc run: quantiles of total_counts, n_genes, pct_mt, complexity;
        how many cells the CURRENT gates keep and remove (and how many each gate fails); the MAD
        suggestions (what 'auto' picks). Use it to choose thresholds, then set_params + run_phase('qc')."""
        st = await studio.json("GET", "/api/workflow")
        _, cols = summaries.decode_columns((await studio.request("GET", "/api/data/qc/cells")).content)
        return summaries.qc_summary(cols, st["parameters"]["qc"], (st["runs"].get("qc") or {}).get("resolved"),
                                    st["is_current"]["qc"])

    @mcp.tool(annotations=READ)
    async def scree_summary() -> dict[str, Any]:
        """The PCA scree in a few numbers: variance of the first PCs, elbow, PCs needed for 50/70/80/90 % of
        the variance, jackstraw selection, and the use_pcs parameter. From the last features run."""
        st = await studio.json("GET", "/api/workflow")
        rows = await studio.json("GET", "/api/data/features/scree")
        return summaries.scree_summary(rows, (st["runs"].get("features") or {}).get("resolved"),
                                       st["parameters"]["features"].get("use_pcs"))

    @mcp.tool(annotations=READ)
    async def cluster_sweep() -> dict[str, Any]:
        """The resolution sweep as rows (resolution, clusters, mean_pairwise_ari = stability across seeds,
        modularity, ...) from the last explore_cluster or auto cluster run. Stability only: it does not
        recommend a resolution."""
        st = await studio.json("GET", "/api/workflow")
        rows = await studio.json("GET", "/api/data/cluster/sweep")
        return dict(rows=summaries.sweep_summary(rows), cluster_resolution=st["parameters"]["cluster"].get("resolution"),
                    resolved=(st["runs"].get("cluster") or {}).get("resolved"))

    @mcp.tool(annotations=READ)
    async def umap_summary() -> dict[str, Any]:
        """The cluster sizes (largest first) with their median UMAP position and QC metrics, and the extent
        of the layout. Needs umap and cluster runs."""
        header, cols = summaries.decode_columns((await studio.request("GET", "/api/data/umap/embedding")).content)
        return summaries.umap_summary(header, cols)

    @mcp.tool(annotations=READ)
    async def doublet_summary() -> dict[str, Any]:
        """Doublet scores: flagged cells, score quantiles, the threshold. Needs the doublets run."""
        header, cols = summaries.decode_columns((await studio.request("GET", "/api/data/doublets/scores")).content)
        hist = await studio.json("GET", "/api/data/doublets/hist")
        return summaries.doublet_summary(header, cols, hist)

    @mcp.tool(annotations=READ)
    async def markers_summary(top: Annotated[int, Field(ge=1, le=50)] = 5,
                              max_p_adj: Annotated[float, Field(gt=0, le=1)] = 0.05,
                              min_abs_log2fc: Annotated[float, Field(ge=0)] = 0.25,
                              contrast: str | None = None) -> dict[str, Any]:
        """Markers at a glance, from the last markers run: per contrast the tested genes, how many pass
        max_p_adj and min_abs_log2fc (up and down), and the top genes of each direction by score
        (gene, score, log2fc, pct_a, pct_b, p_adj; score is the 0 to 1 marker score of the table). Also the test, the p adjustment, the p-value caveat and the
        tool's warnings. `contrast` limits it to one label from the table (e.g. '3 vs rest')."""
        path = "/api/data/markers/table"
        first = await studio.json("GET", path, params={"limit": 1, **({"contrast": contrast} if contrast else {})})
        sig = {"max_p_adj": max_p_adj, "min_abs_log2fc": min_abs_log2fc, "tested": "true"}
        out = []
        for label in [contrast] if contrast else first["contrasts"]:
            base = {"contrast": label, **sig}
            tested = await studio.json("GET", path, params={"contrast": label, "tested": "true", "limit": 1})
            row: dict[str, Any] = dict(contrast=label, tested=tested["total"])
            for direction in ("up", "down"):
                r = await studio.json("GET", path, params={**base, "direction": direction, "sort": "score",
                                                           "order": "desc", "limit": top})
                row[f"significant_{direction}"] = r["total"]
                row[f"top_{direction}"] = [{k: x.get(k) for k in ("gene", "score", "log2fc", "pct_a", "pct_b", "p_adj")}
                                           for x in r["rows"]]
            out.append(row)
        dec = await studio.json("GET", "/api/data/markers/decisions")
        return summaries.markers_summary(out, (dec.get("diagnostics") or {}).get("test"), first.get("p_adjust"),
                                         first.get("p_caveat"), dec.get("warnings") or [],
                                         dict(max_p_adj=max_p_adj, min_abs_log2fc=min_abs_log2fc, top=top))

    # ---- the workflow file and the script ----
    @mcp.tool(annotations=READ)
    async def export_script() -> str:
        """The shell script that reruns the analysis with the current parameters (422 if a parameter has no
        command-line flag yet)."""
        return await studio.text("GET", "/api/export/script")

    @mcp.tool(annotations=READ)
    async def save_workflow(fmt: Literal["yaml", "json"] = "yaml") -> str:
        """The shareable workflow file as text (parameters, runs, decision log; no machine-specific
        threads). cellStudio also autosaves it in its output directory."""
        return await studio.text("GET", "/api/workflow/save", params=dict(fmt=fmt))

    @mcp.tool(annotations=DESTRUCTIVE)
    async def load_workflow(path: str, input: str | None = None, outdir: str | None = None) -> dict[str, Any]:
        """Replace the session with a saved workflow file (path on the machine running cellStudio), as the
        UI's Load does. input/outdir replace the saved ones; a locked phase whose store is missing becomes
        stale. 409 if a job runs or the input differs from the saved fingerprint."""
        return state_view(await studio.json("POST", "/api/workflow/load",
                                            json=dict(path=path, input=input, outdir=outdir)), parameters=False)

    return mcp


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="cellStudio-mcp", description="MCP server that operates a running cellStudio.")
    ap.add_argument("--url", default=os.environ.get("CELLSTUDIO_URL", DEFAULT_URL),
                    help=f"cellStudio address (default {DEFAULT_URL}, or $CELLSTUDIO_URL)")
    ap.add_argument("--transport", choices=("stdio", "http"), default="stdio",
                    help="stdio (default) or streamable HTTP, bound to 127.0.0.1 only")
    ap.add_argument("--port", type=int, default=8766, help="port of the HTTP transport (default 8766)")
    args = ap.parse_args(argv)
    build_server(args.url, port=args.port).run(transport="stdio" if args.transport == "stdio" else "streamable-http")


if __name__ == "__main__":
    main()
