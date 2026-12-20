# cellStudio MCP server

An agent operates cellStudio the way a user does: it sets parameters, runs a phase, reads what the phase
produced, locks and reopens. The user watches the same session in the browser.

## Start it

1. Start cellStudio as usual (`cellStudio --input FILE --outdir DIR`, default `http://127.0.0.1:8765`).
2. Install the extra: `pip install "cellTools[mcp]"` (`mcp>=1.10,<2`, `httpx`, `numpy`).
3. Register it in Claude Code (stdio, one process per agent session):

```bash
claude mcp add cellstudio -- cellStudio-mcp
claude mcp add cellstudio -- cellStudio-mcp --url http://127.0.0.1:9000   # cellStudio on another port
claude mcp add cellstudio -e CELLSTUDIO_URL=http://127.0.0.1:9000 -- cellStudio-mcp
```

With `uv` and no install: `claude mcp add cellstudio -- uvx --from "cellTools[mcp]" cellStudio-mcp`.

Streamable HTTP instead of stdio, bound to `127.0.0.1` only (no flag changes the host):

```bash
cellStudio-mcp --transport http --port 8766       # endpoint http://127.0.0.1:8766/mcp
claude mcp add --transport http cellstudio http://127.0.0.1:8766/mcp
```

If cellStudio is not running, every tool returns "cannot reach cellStudio at URL" with the command to start it.

### Change the target while the server runs

The tool `connect(url)` points the server at another cellStudio until it is called again. `get_session` shows
the address in use (`url`) and the build that runs there (`build`, the git commit). Use it when an agent
starts its own cellStudio from its worktree on a free port, so the MCP configuration needs no fixed port:

```bash
CELLTOOLS_BIN_DIR=$PWD/rust/target/release cellStudio --dev --no-browser --port 8771 --outdir "$TMPDIR/cs-work"
# then call the tool: connect(url="http://127.0.0.1:8771")
```

The proxy token (`CELLSTUDIO_PROXY_TOKEN`) goes only to the address the server started with (`--url` or
`$CELLSTUDIO_URL`). An address that `connect` sets never gets it.

### Is anyone working?

`GET /api/activity` (no session needed, behind the proxy token like the rest) returns
`{build, jobs_running, active_sessions, stalled_sessions, last_activity, idle_seconds, stall_seconds}`.
A browser counts as active for 20 minutes after its last page load or write (POST/PUT/PATCH/DELETE), and as
stalled after that. Polling GETs and event streams do not count. The production deploy uses this endpoint
to wait until nobody works before it restarts the service.

## Decisions

- **HTTP, not an import of `core.py`.** The MCP server is a client of the cellStudio API. The UI and the
  agent share one session (one `JobRunner`, one workflow, one autosave), so the agent's actions show up
  live and the two cannot disagree. The server holds no analysis state. It adds a compact schema, a
  compact state, waiting for jobs and the summaries.
- **No more rights than the UI.** Every tool maps to an endpoint the UI uses. Locked phases, a running job,
  a missing upstream run, a changed input and invalid values come back as tool errors that carry the HTTP
  status and the reason (for example `HTTP 409: phase 'qc' is locked`, and for a busy runner
  `(running job: <id>)`). There is no tool to change `input` or `outdir` (`set_params` target `settings`
  accepts `seed`, `threads` and `verbosity` only). The only path argument is `load_workflow(path, input, outdir)`, the
  same fields as the UI's Load. The guide tells the agent not to work around a 409.
- **No raw plot data.** The data endpoints return one value per cell (100k rows). The summary tools read
  them from the API and reduce them in the MCP process (`ui/mcp/summaries.py`), so the backend and the mock
  are unchanged. `qc_summary` uses the same gates, comparisons and MAD bound as the QC screen
  (`static/js/lib/qcmath.js`).
- **Failed jobs are errors.** `run_phase` and `get_job` raise the job's last log lines for a failed or
  cancelled job; a job still running at the timeout is returned as running with its id and log tail and
  keeps going.
- **Locking is deliberate.** The tool descriptions and the guide say that lock/reopen are the user's
  decisions. The server cannot enforce it (the UI can reopen too); tool annotations mark `reopen_phase`,
  `cancel_job` and `load_workflow` as destructive so a client can ask the user first.
- **The opt-in auto rules did not beat the defaults.** `get_schema` shows each field's recommendation label
  and `opt_in` (an auto rule exists but is not the default: status opt-in, unvalidated or diagnostic). The
  guide tells the agent to use them only on request or with a stated reason, and that the cluster sweep
  shows stability, not a recommended resolution.

## Tools

Read: `get_session()` (the modality and the choices; modality is null before the landing pick), `get_schema(phase?, advanced?)`, `get_state(phase?)`, `get_decisions(phase)`, `get_log(phase, lines)`,
`get_job(job_id, wait_seconds, log_lines)`, `export_script()`, `save_workflow(fmt)`.

Change: `start_session(modality, input)` (once, for a cellStudio started without `--input`), `set_params(phase, values)` (phase is a phase, `explore` or `settings`), `run_phase(phase,
wait_seconds=900)`, `explore_cluster(wait_seconds)`, `fingerprint_input(wait_seconds)`, `cancel_job(job_id)`,
`lock_phase(phase)`, `reopen_phase(phase)`, `load_workflow(path, input?, outdir?)`.

Summaries: `qc_summary()` (quantiles of the four metrics, cells kept and removed under the current gates
and per gate, the MAD suggestions, mito level), `scree_summary()`, `cluster_sweep()` (rows),
`umap_summary()` (cluster sizes, centres, median metrics), `doublet_summary()`, `markers_summary(top, max_p_adj,
min_abs_log2fc, contrast)` (per contrast: tested genes, significant up and down, top genes each way by marker score; the test, the
p adjustment and the warnings).

Also: the resource `cellstudio://guide`, the prompt `operate_cellstudio` and the same text as the server
`instructions` (phase order, the loop, that locking is deliberate, that the opt-in auto rules did not beat
the defaults, no raw plot data).

Not exposed, on purpose: the raw data endpoints (`/api/data/.../cells`, `embedding`, `scores`, and the ATAC `qc/metrics`), the SSE
event stream (jobs are waited on by polling), editing `input`/`outdir`, `/api/dev/events`, and any tool that
reads or writes a file other than `load_workflow`. `save_workflow` returns the text; it does not take a path.

## Limits

- Summaries need the phase to have run; before that they return the API's 404 as an error.
- `qc_summary` describes the last QC run's table. A changed `mt_prefix` shows after a re-run
  (`data_is_current` says whether the last run used the current parameters).
- One job at a time, as in the UI. A waiting `run_phase` ties up that tool call, not the server.
- No authentication of its own, like cellStudio: do not point `--url` at a cellStudio on an untrusted network.
- Behind a gateway that checks `X-Proxy-Token` (see [container.md](container.md)): set `CELLSTUDIO_PROXY_TOKEN`
  in the environment of the MCP process. It is sent as that header on every request, including the job polling.
  It is never logged or returned in a tool result or error. Unset, nothing changes. A missing or wrong token
  gives the tool error `HTTP 401: unauthorized; ...` that names the variable. Do not put the value on the command
  line or in `~/.claude.json`: let a launcher script read it from a protected file (see below).
