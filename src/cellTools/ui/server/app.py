"""FastAPI app factory: thin handlers over ``cellTools.ui.server.core``."""
from __future__ import annotations

import asyncio
import gzip
import hmac
import json
import os
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Any

from fastapi import Depends, FastAPI, Request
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
from cellTools.ui.server.sessions import Registry, valid_sid
from cellTools.workflow import Workflow

DEFAULT_STATIC = Path(__file__).resolve().parent.parent / "static"
PLACEHOLDER = """<!doctype html><meta charset="utf-8"><title>cellStudio</title>
<h1>cellStudio</h1><p>The backend is running; the web interface is not installed
(<code>cellTools/ui/static/</code> is missing). The API is at <a href="/api/docs">/api/docs</a>.</p>"""


DEV_SCRIPT = '<script src="js/dev-reload.js"></script>'
DEV_POLL = 0.3
PROXY_TOKEN_ENV = "CELLSTUDIO_PROXY_TOKEN"
PROXY_HEADER = b"x-proxy-token"
COOKIE_DAYS = 30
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


def current(request: Request) -> core.Session:
    """The session of this request (set by the ``with_session`` middleware)."""
    return request.state.session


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
               cache_size_gb: float = DEFAULT_LIMIT_GB, sessions: bool = False,
               default_input: str | None = None, default_modality: str = "rna") -> FastAPI:
    """The cellStudio API for ``workflow``; ``static_dir`` (default ``cellTools/ui/static``) is served at /.

    ``dev``: no-cache static files, a reload script in index.html and the SSE endpoint
    ``/api/dev/events`` that announces changes under the static dir. Nothing of it exists otherwise.
    Env ``CELLSTUDIO_PROXY_TOKEN`` set: every request needs the header ``X-Proxy-Token`` with that value.
    ``GET /api/activity`` tells a deploy whether anyone is working (see ``build.Activity``).

    ``sessions``: one session per browser (``sessions.Registry``) under ``outdir/sessions/``, all of them
    starting from ``default_input`` (or the landing screen); ``workflow`` is not used then."""
    registry = None
    if sessions:
        registry = Registry(outdir, runner=runner, default_input=default_input, default_modality=default_modality,
                            cache_limit_gb=cache_size_gb, threads=threads, autosave=autosave)
        session = None
    else:
        session = core.Session(workflow, runner, autosave, cache_size_gb, outdir, threads)
    runner = registry.runner if registry else session.runner

    @asynccontextmanager
    async def lifespan(_: FastAPI):
        if registry is not None:
            registry.start()  # stale half-built cache entries, then the hourly expiry sweep
        yield

    app = FastAPI(title="cellStudio", docs_url="/api/docs", openapi_url="/api/openapi.json", lifespan=lifespan)
    app.state.session, app.state.registry = session, registry
    activity = app.state.activity = Activity()
    token = os.environ.get(PROXY_TOKEN_ENV)
    if token:
        app.add_middleware(ProxyTokenGuard, token=token)

    @app.middleware("http")
    async def with_session(request: Request, call_next):
        """The browser's id (cookie ``cellstudio_sid``, made here if missing), its session, its activity."""
        path = request.url.path
        sid = request.cookies.get(COOKIE)
        new = not valid_sid(sid)
        if new:
            sid = Activity.new_id()
        user = is_user_request(request.method, path)
        if user:
            activity.stamp(sid)
        s = registry.get(sid) if registry is not None else session
        request.state.session = s
        if s.workflow is None and path.startswith("/api/") and path not in OPEN_PATHS \
                and not path.startswith("/api/examples"):
            response = JSONResponse(status_code=409, content=dict(detail="no session yet: choose a modality (POST /api/session)"))
        else:
            response = await call_next(request)
        if registry is not None and user:
            registry.seen(sid)
        if new and (user or registry is not None):
            # Secure behind the https gateway (it sets X-Forwarded-Proto); a plain-http local run keeps working
            secure = request.headers.get("x-forwarded-proto") == "https"
            response.set_cookie(COOKIE, sid, max_age=COOKIE_DAYS * 24 * 3600, httponly=True, samesite="lax",
                                secure=secure)
        return response

    @app.get("/api/activity")
    def get_activity():
        """Is anyone working? Jobs queued/running, browsers active in the last 20 min, the build."""
        return activity.summary(runner.running())

    @app.get("/api/session")
    def get_session(s: core.Session = Depends(current)):
        return dict(core.session_info(s), build=build_id())

    @app.post("/api/session")
    def post_session(body: SessionBody, s: core.Session = Depends(current)):
        return core.start_session(s, body.modality, body.input)

    @app.get("/api/examples")
    def get_examples(s: core.Session = Depends(current)):
        return core.example_list(s)

    @app.post("/api/examples/{dataset_id}/download")
    def post_example_download(dataset_id: str, s: core.Session = Depends(current)):
        return core.example_download(s, dataset_id)

    @app.exception_handler(core.ApiError)
    async def api_error(_: Request, e: core.ApiError):
        return JSONResponse(status_code=e.status, content=dict(detail=e.message))

    @app.get("/api/schema")
    def schema(s: core.Session = Depends(current)):
        return core.schema_info(s.workflow)

    @app.get("/api/workflow")
    def get_workflow(s: core.Session = Depends(current)):
        return core.workflow_state(s)

    @app.put("/api/workflow/params")
    def put_params(body: ParamsBody, s: core.Session = Depends(current)):
        return core.set_params(s, body.phase, body.values)

    @app.post("/api/workflow/load")
    def load(body: LoadBody, s: core.Session = Depends(current)):
        return core.load_workflow(s, body.path, body.input, body.outdir, body.content, body.format)

    @app.get("/docs/{rel:path}")
    def get_doc(rel: str):
        found = docs.read(rel)
        if found is None:
            raise core.ApiError(404, f"{rel}: no such document")
        return Response(found[0], media_type=found[1])

    @app.get("/api/workflow/save")
    def save(fmt: str = "yaml", s: core.Session = Depends(current)):
        text, media = core.save_text(s, fmt)
        return Response(text, media_type=media,
                        headers={"Content-Disposition": f'attachment; filename="workflow.{fmt}"'})

    @app.post("/api/input/fingerprint")
    def fingerprint(s: core.Session = Depends(current)):
        return core.fingerprint_job(s).info()

    @app.post("/api/cache/clear")
    def clear_cache(s: core.Session = Depends(current)):
        return core.clear_cache(s)

    @app.post("/api/phases/cluster/explore")
    def explore(s: core.Session = Depends(current)):
        return core.explore_cluster(s).info()

    @app.post("/api/phases/qc/explore")
    def explore_qc(s: core.Session = Depends(current)):
        return core.explore_qc(s).info()

    @app.post("/api/phases/{phase}/run")
    def run(phase: str, s: core.Session = Depends(current)):
        return core.run_phase(s, phase).info()

    @app.get("/api/phases/{phase}/log")
    def phase_log(phase: str, s: core.Session = Depends(current)):
        return PlainTextResponse(core.phase_log(s, phase))

    @app.post("/api/phases/{phase}/lock")
    def lock(phase: str, s: core.Session = Depends(current)):
        return core.lock_phase(s, phase)

    @app.post("/api/phases/{phase}/reopen")
    def reopen(phase: str, s: core.Session = Depends(current)):
        return core.reopen_phase(s, phase)

    @app.get("/api/jobs/{job_id}")
    def job(job_id: str, s: core.Session = Depends(current)):
        return core.get_job(s, job_id).info()

    @app.get("/api/jobs/{job_id}/events")
    def events(job_id: str, s: core.Session = Depends(current)):
        j = core.get_job(s, job_id)

        def gen():
            for ev in j.stream():
                yield ": keepalive\n\n" if ev is None else f"data: {json.dumps(ev)}\n\n"

        return StreamingResponse(gen(), media_type="text/event-stream",
                                 headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"})

    @app.post("/api/jobs/{job_id}/cancel")
    def cancel(job_id: str, s: core.Session = Depends(current)):
        return core.cancel_job(s, job_id)

    @app.get("/api/data/{phase}/{name}")
    def plot_data(phase: str, name: str, request: Request, s: core.Session = Depends(current)):
        kind, payload = core.plot_data(s, phase, name, dict(request.query_params))
        if kind == "json":
            return JSONResponse(payload)
        body = data.encode_columns(payload)
        headers = {}
        if "gzip" in request.headers.get("accept-encoding", ""):
            body, headers["Content-Encoding"] = gzip.compress(body, compresslevel=3), "gzip"
        return Response(body, media_type=data.MEDIA_TYPE, headers=headers)

    @app.get("/api/export/script")
    def export(s: core.Session = Depends(current)):
        return PlainTextResponse(core.export_script(s), media_type="text/x-shellscript")

    @app.get("/api/export/markers")
    def export_markers(fmt: str = "tsv", contrast: str | None = None, s: core.Session = Depends(current)):
        body, filename, media = core.export_markers(s, fmt, contrast)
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
