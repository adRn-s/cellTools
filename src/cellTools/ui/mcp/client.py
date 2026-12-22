"""A thin async client of the cellStudio HTTP API: the MCP server holds no state of its own."""
from __future__ import annotations

import json
import os
from collections import deque
from typing import Any

import httpx
from mcp.server.fastmcp.exceptions import ToolError

DEFAULT_URL = "http://127.0.0.1:8765"
TERMINAL = ("done", "failed", "cancelled")


class StudioError(ToolError):
    """The API refused (409 locked/busy, 422 bad value, 404 nothing yet) or is not reachable."""


class Studio:
    def __init__(self, base_url: str = DEFAULT_URL, timeout: float = 120.0):
        self.base_url = self.start_url = base_url.rstrip("/")
        self.timeout = timeout
        # Shared secret for a gateway that checks X-Proxy-Token. Read once, kept private, sent on every
        # request to the start address (the job polling goes through the same client), never logged or
        # put in a message, and never sent to an address chosen later with connect().
        self._token = os.environ.get("CELLSTUDIO_PROXY_TOKEN") or None
        self._http = self._client()

    def _client(self) -> httpx.AsyncClient:
        token = self._token if self.base_url == self.start_url else None
        headers = {"X-Proxy-Token": token} if token else None
        return httpx.AsyncClient(base_url=self.base_url, timeout=self.timeout, headers=headers)

    async def connect(self, url: str) -> None:
        """Talk to the cellStudio at ``url`` from now on (an agent's own instance on a free port)."""
        url = url.strip().rstrip("/")
        if not url.startswith(("http://", "https://")):
            raise StudioError(f"{url!r}: give the full address, e.g. http://127.0.0.1:8771")
        old = self._http
        self.base_url = url
        self._http = self._client()
        await old.aclose()

    async def aclose(self) -> None:
        await self._http.aclose()

    async def request(self, method: str, path: str, **kw: Any) -> httpx.Response:
        try:
            r = await self._http.request(method, path, **kw)
        except httpx.TransportError as e:
            raise StudioError(f"cannot reach cellStudio at {self.base_url} ({type(e).__name__}); "
                              "start it with `cellStudio --outdir <dir> [--input <file>]`") from e
        if r.status_code >= 400:
            try:
                detail = r.json().get("detail", r.text)
            except ValueError:
                detail = r.text
            if isinstance(detail, list):  # a 422 from request validation
                detail = "; ".join(str(d.get("msg", d)) if isinstance(d, dict) else str(d) for d in detail)
            msg = f"HTTP {r.status_code}: {detail}"
            if r.status_code == 401 and self.base_url != self.start_url:
                msg += "; this address wants a proxy token, which is only sent to the start address"
            elif r.status_code == 401:
                msg += ("; the proxy token was rejected, check CELLSTUDIO_PROXY_TOKEN in the MCP process"
                        if self._token else
                        "; cellStudio wants a proxy token, set CELLSTUDIO_PROXY_TOKEN in the MCP process")
            if self._token:
                msg = msg.replace(self._token, "***")
            if r.status_code == 409 and "job" in str(detail).lower():
                job = (await self._http.get("/api/workflow")).json().get("running_job")
                if job:
                    msg += f" (running job: {job})"
            raise StudioError(msg)
        return r

    async def json(self, method: str, path: str, **kw: Any) -> Any:
        return (await self.request(method, path, **kw)).json()

    async def text(self, method: str, path: str, **kw: Any) -> str:
        return (await self.request(method, path, **kw)).text

    async def job_log(self, job_id: str, tail: int) -> list[str]:
        """The last ``tail`` log lines of a job: the events replay (it ends once the job is over)."""
        lines: deque[str] = deque(maxlen=tail)
        try:
            async with self._http.stream("GET", f"/api/jobs/{job_id}/events") as r:
                if r.status_code >= 400:
                    return []
                async for line in r.aiter_lines():
                    if line.startswith("data: "):
                        ev = json.loads(line[6:])
                        if ev.get("type") == "log":
                            lines.append(ev["line"])
        except httpx.TransportError as e:
            raise StudioError(f"lost the connection to cellStudio at {self.base_url} ({type(e).__name__})") from e
        return list(lines)
