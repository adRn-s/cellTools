"""FastAPI app factory: thin handlers over ``cellTools.ui.server.core``."""
from __future__ import annotations

import asyncio
import gzip
import hmac
import json
import os
from pathlib import Path
from typing import Any

from fastapi import FastAPI, Request
from fastapi.responses import (
    FileResponse,
    HTMLResponse,
    JSONResponse,
    PlainTextResponse,
    Response,
    StreamingResponse,
)
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from cellTools.ui.server import core, data, docs
from cellTools.ui.server.build import COOKIE, Activity, build_id, is_user_request
from cellTools.ui.server.cache import DEFAULT_LIMIT_GB
from cellTools.ui.server.jobs import JobRunner
from cellTools.workflow import Workflow

DEFAULT_STATIC = Path(__file__).resolve().parent.parent / "static"
PLACEHOLDER = """<!doctype html><meta charset="utf-8"><title>cellStudio</title>
<h1>cellStudio</h1><p>The backend is running; the web interface is not installed
(<code>cellTools/ui/static/</code> is missing). The API is at <a href="/api/docs">/api/docs</a>.</p>"""


DEV_SCRIPT = '<script src="js/dev-reload.js"></script>'
DEV_POLL = 0.3
PROXY_TOKEN_ENV = "CELLSTUDIO_PROXY_TOKEN"
PROXY_HEADER = b"x-proxy-token"
OPEN_PATHS = ("/api/session", "/api/activity", "/api/docs", "/api/openapi.json", "/api/dev/events")


class NoCacheStatic(StaticFiles):
    """Static files that the browser must re-fetch every time (``--dev`` only)."""

    async def get_response(self, path, scope):
        resp = await super().get_response(path, scope)
        resp.headers["Cache-Control"] = "no-store"
        return resp


class ProxyTokenGuard:
    """ASGI middleware: every request must carry ``X-Proxy-Token`` equal to ``token``, else 401
    before the app runs. Streams (SSE) pass through untouched once the header matched."""

    def __init__(self, app, token: str):
        self.app = app
        self.token = token.encode()

    async def __call__(self, scope, receive, send):
        if scope["type"] == "lifespan":
            return await self.app(scope, receive, send)
        got = next((v for k, v in scope["headers"] if k == PROXY_HEADER), b"")
        if hmac.compare_digest(got, self.token):
            return await self.app(scope, receive, send)
        if scope["type"] == "websocket":
            return await send({"type": "websocket.close", "code": 1008})
        await JSONResponse(dict(detail="unauthorized"), status_code=401)(scope, receive, send)


def snapshot(root: Path) -> dict[str, int]:
    """Relative path -> mtime (ns) of every file under ``root``."""
    out = {}
    for p in root.rglob("*"):
        try:
            if p.is_file():
                out[str(p.relative_to(root))] = p.stat().st_mtime_ns
        except OSError:
            pass
    return out


class ParamsBody(BaseModel):
    phase: str
    values: dict[str, Any] = Field(default_factory=dict)


class LoadBody(BaseModel):
    """A server-side ``path``, or the text of a file read in the browser (``content`` + ``format``)."""
    path: str | None = None
    content: str | None = None
    format: str | None = None
    input: str | None = None
    outdir: str | None = None


class SessionBody(BaseModel):
    modality: str
    input: str


def create_app(workflow: Workflow | None, *, outdir: str | Path | None = None, threads: int | None = None,
               static_dir: str | Path | None = None, autosave: bool = True,
               runner: JobRunner | None = None, dev: bool = False,
               cache_size_gb: float = DEFAULT_LIMIT_GB) -> FastAPI:
    """The cellStudio API for ``workflow``; ``static_dir`` (default ``cellTools/ui/static``) is served at /.

    ``dev``: no-cache static files, a reload script in index.html and the SSE endpoint
    ``/api/dev/events`` that announces changes under the static dir. Nothing of it exists otherwise.
    Env ``CELLSTUDIO_PROXY_TOKEN`` set: every request needs the header ``X-Proxy-Token`` with that value.
    ``GET /api/activity`` tells a deploy whether anyone is working (see ``build.Activity``)."""
    session = core.Session(workflow, runner, autosave, cache_size_gb, outdir, threads)
    app = FastAPI(title="cellStudio", docs_url="/api/docs", openapi_url="/api/openapi.json")
    app.state.session = session
    activity = app.state.activity = Activity()
    token = os.environ.get(PROXY_TOKEN_ENV)
    if token:
        app.add_middleware(ProxyTokenGuard, token=token)

    @app.middleware("http")
    async def need_session(request: Request, call_next):
        if session.workflow is None and request.url.path.startswith("/api/") and request.url.path not in OPEN_PATHS \
                and not request.url.path.startswith("/api/examples"):
            return JSONResponse(status_code=409, content=dict(detail="no session yet: choose a modality (POST /api/session)"))
        return await call_next(request)

    @app.middleware("http")
    async def track_activity(request: Request, call_next):
        if not is_user_request(request.method, request.url.path):
            return await call_next(request)
        sid = request.cookies.get(COOKIE)
        new = sid is None
        if new:
            sid = Activity.new_id()
        activity.stamp(sid)
        response = await call_next(request)
        if new:
            response.set_cookie(COOKIE, sid, max_age=30 * 24 * 3600, httponly=True, samesite="lax")
        return response

    @app.get("/api/session")
    def get_session():
        return dict(core.session_info(session), build=build_id())

    @app.get("/api/activity")
    def get_activity():
        """Is anyone working? Jobs queued/running, browsers active in the last 20 min, the build."""
        return activity.summary(session.runner.running())

    @app.post("/api/session")
    def post_session(body: SessionBody):
        return core.start_session(session, body.modality, body.input)

    @app.get("/api/examples")
    def get_examples():
        return core.example_list(session)

    @app.post("/api/examples/{dataset_id}/download")
    def post_example_download(dataset_id: str):
        return core.example_download(session, dataset_id)

    @app.exception_handler(core.ApiError)
    async def api_error(_: Request, e: core.ApiError):
        return JSONResponse(status_code=e.status, content=dict(detail=e.message))

    @app.get("/api/schema")
    def schema():
        return core.schema_info(session.workflow)

    @app.get("/api/workflow")
    def get_workflow():
        return core.workflow_state(session)

    @app.put("/api/workflow/params")
    def put_params(body: ParamsBody):
        return core.set_params(session, body.phase, body.values)

    @app.post("/api/workflow/load")
    def load(body: LoadBody):
        return core.load_workflow(session, body.path, body.input, body.outdir, body.content, body.format)

    @app.get("/docs/{rel:path}")
    def get_doc(rel: str):
        found = docs.read(rel)
        if found is None:
            raise core.ApiError(404, f"{rel}: no such document")
        return Response(found[0], media_type=found[1])

    @app.get("/api/workflow/save")
    def save(fmt: str = "yaml"):
        text, media = core.save_text(session, fmt)
        return Response(text, media_type=media,
                        headers={"Content-Disposition": f'attachment; filename="workflow.{fmt}"'})

    @app.post("/api/input/fingerprint")
    def fingerprint():
        return core.fingerprint_job(session).info()

    @app.post("/api/cache/clear")
    def clear_cache():
        return core.clear_cache(session)

    @app.post("/api/phases/cluster/explore")
    def explore():
        return core.explore_cluster(session).info()

    @app.post("/api/phases/qc/explore")
    def explore_qc():
        return core.explore_qc(session).info()

    @app.post("/api/phases/{phase}/run")
    def run(phase: str):
        return core.run_phase(session, phase).info()

    @app.get("/api/phases/{phase}/log")
    def phase_log(phase: str):
        return PlainTextResponse(core.phase_log(session, phase))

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
        kind, payload = core.plot_data(session, phase, name, dict(request.query_params))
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

    @app.get("/api/export/markers")
    def export_markers(fmt: str = "tsv", contrast: str | None = None):
        body, filename, media = core.export_markers(session, fmt, contrast)
        headers = {"Content-Disposition": f'attachment; filename="{filename}"'}
        if isinstance(body, Path):
            return FileResponse(body, media_type=media, headers=headers)
        return Response(body, media_type=media, headers=headers)

    static = Path(static_dir) if static_dir else DEFAULT_STATIC
    if dev:
        @app.get("/api/dev/events")
        async def dev_events(request: Request):
            async def gen():
                seen = await asyncio.to_thread(snapshot, static)
                yield "data: {\"type\": \"hello\"}\n\n"
                idle = 0.0
                while not await request.is_disconnected():
                    await asyncio.sleep(DEV_POLL)
                    now = await asyncio.to_thread(snapshot, static)
                    if now != seen:
                        changed = sorted(k for k in now.keys() | seen.keys() if now.get(k) != seen.get(k))
                        seen, idle = now, 0.0
                        yield f"data: {json.dumps(dict(type='reload', files=changed))}\n\n"
                    elif (idle := idle + DEV_POLL) >= 15:
                        idle = 0.0
                        yield ": keepalive\n\n"

            return StreamingResponse(gen(), media_type="text/event-stream",
                                     headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"})

        @app.get("/", response_class=HTMLResponse, include_in_schema=False)
        @app.get("/index.html", response_class=HTMLResponse, include_in_schema=False)
        def dev_index():
            index = static / "index.html"
            if not index.is_file():
                return PLACEHOLDER
            html = index.read_text(encoding="utf-8").replace("</body>", f"  {DEV_SCRIPT}\n</body>", 1)
            return HTMLResponse(html, headers={"Cache-Control": "no-store"})
    if static.is_dir():
        app.mount("/", (NoCacheStatic if dev else StaticFiles)(directory=static, html=True), name="static")
    else:
        @app.get("/", response_class=HTMLResponse)
        def placeholder():
            return PLACEHOLDER

    return app
