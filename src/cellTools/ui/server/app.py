"""FastAPI app factory: thin handlers over ``cellTools.ui.server.core``."""
from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any

from fastapi import FastAPI, Request
from fastapi.responses import (
    HTMLResponse,
    JSONResponse,
    PlainTextResponse,
    Response,
    StreamingResponse,
)
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from cellTools.ui.server import core, data
from cellTools.ui.server.jobs import JobRunner
from cellTools.workflow import Workflow

DEFAULT_STATIC = Path(__file__).resolve().parent.parent / "static"
PLACEHOLDER = """<!doctype html><meta charset="utf-8"><title>cellStudio</title>
<h1>cellStudio</h1><p>The backend is running; the web interface is not installed
(<code>cellTools/ui/static/</code> is missing). The API is at <a href="/docs">/docs</a>.</p>"""


class ParamsBody(BaseModel):
    phase: str
    values: dict[str, Any] = Field(default_factory=dict)


class LoadBody(BaseModel):
    path: str
    input: str | None = None
    outdir: str | None = None


def create_app(workflow: Workflow, *, static_dir: str | Path | None = None, autosave: bool = True,
               runner: JobRunner | None = None) -> FastAPI:
    """The cellStudio API for ``workflow``; ``static_dir`` (default ``cellTools/ui/static``) is served at /."""
    session = core.Session(workflow, runner, autosave)
    app = FastAPI(title="cellStudio", docs_url="/docs", openapi_url="/api/openapi.json")
    app.state.session = session

    @app.exception_handler(core.ApiError)
    async def api_error(_: Request, e: core.ApiError):
        return JSONResponse(status_code=e.status, content=dict(detail=e.message))

    @app.get("/api/schema")
    def schema():
        return core.schema_info()

    @app.get("/api/workflow")
    def get_workflow():
        return core.workflow_state(session)

    @app.put("/api/workflow/params")
    def put_params(body: ParamsBody):
        return core.set_params(session, body.phase, body.values)

    @app.post("/api/workflow/load")
    def load(body: LoadBody):
        return core.load_workflow(session, body.path, body.input, body.outdir)

    @app.get("/api/workflow/save")
    def save(fmt: str = "yaml"):
        text, media = core.save_text(session, fmt)
        return Response(text, media_type=media,
                        headers={"Content-Disposition": f'attachment; filename="workflow.{fmt}"'})

    @app.post("/api/input/fingerprint")
    def fingerprint():
        return core.fingerprint_job(session).info()

    @app.post("/api/phases/cluster/explore")
    def explore():
        return core.explore_cluster(session).info()

    @app.post("/api/phases/{phase}/run")
    def run(phase: str):
        return core.run_phase(session, phase).info()

    @app.post("/api/phases/{phase}/lock")
    def lock(phase: str):
        return core.lock_phase(session, phase)

    @app.post("/api/phases/{phase}/reopen")
    def reopen(phase: str):
        return core.reopen_phase(session, phase)

    @app.get("/api/jobs/{job_id}")
    def job(job_id: str):
        return core.get_job(session, job_id).info()

    @app.get("/api/jobs/{job_id}/events")
    def events(job_id: str):
        j = core.get_job(session, job_id)

        def gen():
            for ev in j.stream():
                yield ": keepalive\n\n" if ev is None else f"data: {json.dumps(ev)}\n\n"

        return StreamingResponse(gen(), media_type="text/event-stream",
                                 headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"})

    @app.post("/api/jobs/{job_id}/cancel")
    def cancel(job_id: str):
        return core.cancel_job(session, job_id)

    @app.get("/api/data/{phase}/{name}")
    def plot_data(phase: str, name: str, request: Request):
        kind, payload = core.plot_data(session, phase, name)
        if kind == "json":
            return JSONResponse(payload)
        body = data.encode_columns(payload)
        headers = {}
        if "gzip" in request.headers.get("accept-encoding", ""):
            body, headers["Content-Encoding"] = gzip.compress(body, compresslevel=3), "gzip"
        return Response(body, media_type=data.MEDIA_TYPE, headers=headers)

    @app.get("/api/export/script")
    def export():
        return PlainTextResponse(core.export_script(session), media_type="text/x-shellscript")

    static = Path(static_dir) if static_dir else DEFAULT_STATIC
    if static.is_dir():
        app.mount("/", StaticFiles(directory=static, html=True), name="static")
    else:
        @app.get("/", response_class=HTMLResponse)
        def placeholder():
            return PLACEHOLDER

    return app
