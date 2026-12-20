"""Which code this cellStudio runs (the git commit), and when users last did something in it.

The build id comes from env ``CELLSTUDIO_BUILD``, else the file ``cellTools/BUILD`` that the prod
deploy writes into each release copy of ``src/`` (no ``.git`` there), else ``git describe`` of the
checkout the package is imported from (a dev worktree), else ``"unknown"``."""
from __future__ import annotations

import os
import secrets
import subprocess
import threading
import time
from functools import lru_cache
from pathlib import Path

BUILD_ENV = "CELLSTUDIO_BUILD"
PACKAGE = Path(__file__).resolve().parents[2]  # .../cellTools
BUILD_FILE = PACKAGE / "BUILD"
COOKIE = "cellstudio_sid"
STALL_SECONDS = 20 * 60
FORGET_SECONDS = 7 * 24 * 3600
PAGE_PATHS = ("/", "/index.html")
WRITE_METHODS = ("POST", "PUT", "PATCH", "DELETE")


@lru_cache(maxsize=1)
def build_id() -> str:
    if env := os.environ.get(BUILD_ENV, "").strip():
        return env
    try:
        if text := BUILD_FILE.read_text(encoding="utf-8").strip():
            return text
    except OSError:
        pass
    try:
        out = subprocess.run(["git", "-C", str(PACKAGE), "describe", "--always", "--dirty", "--abbrev=12"],
                             capture_output=True, text=True, timeout=5, check=False)
        if out.returncode == 0 and out.stdout.strip():
            return out.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        pass
    return "unknown"


def is_user_request(method: str, path: str) -> bool:
    """A user did something: a write (POST/PUT/...) or a page load. Polling GETs and SSE streams do not count."""
    return method in WRITE_METHODS or (method == "GET" and path in PAGE_PATHS)


class Activity:
    """Last user request per browser (cookie ``cellstudio_sid``). Active: seen in the last 20 min;
    stalled: seen before that (forgotten after 7 days). A request without the cookie gets a new id
    (a client that drops cookies counts once per request; the deploy only asks whether any is active)."""

    def __init__(self, clock=time.time):
        self.clock = clock
        self.seen: dict[str, float] = {}
        self._lock = threading.Lock()

    @staticmethod
    def new_id() -> str:
        return secrets.token_urlsafe(16)

    def stamp(self, sid: str) -> None:
        with self._lock:
            self.seen[sid] = self.clock()

    def summary(self, jobs_running: int) -> dict:
        now = self.clock()
        with self._lock:
            for sid in [s for s, t in self.seen.items() if now - t > FORGET_SECONDS]:
                del self.seen[sid]
            ages = list(self.seen.values())
        active = sum(now - t <= STALL_SECONDS for t in ages)
        last = max(ages, default=None)
        return dict(build=build_id(), jobs_running=jobs_running, active_sessions=active,
                    stalled_sessions=len(ages) - active, last_activity=last,
                    idle_seconds=None if last is None else round(now - last, 1),
                    stall_seconds=STALL_SECONDS)
