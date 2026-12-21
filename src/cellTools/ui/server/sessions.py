"""Browser sessions of a shared cellStudio (``cellStudio --sessions``, e.g. one public deployment for a team).

Each browser (cookie ``cellstudio_sid``) gets its own ``core.Session``: its own workflow, autosaved in
``<home>/sessions/<sid>/<dataset>/workflow.yaml`` beside the visible result links. ``<home>/cache`` and
the example downloads are shared by all sessions, and one ``JobRunner`` queues every session's jobs.

A session lives 30 days after its last visit (``last_seen``, refreshed on each user request). ``sweep``
deletes expired session folders, then cache entries that no session links to and that nobody used for
30 days, then the least recently used ones above the size limit. Sessions are also dropped from memory
after an idle hour: everything they hold is on disk and is read again on the next request.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import sys
import threading
import time
from pathlib import Path
from typing import Any

from cellTools.ui.server import cache, core
from cellTools.ui.server.jobs import JobRunner

SID_RE = re.compile(r"^[A-Za-z0-9_-]{16,64}$")
TTL_SECONDS = 30 * 24 * 3600
SWEEP_SECONDS = 3600
MEMORY_SECONDS = 3600
SEEN_FILE = "last_seen"
SEEN_EVERY = 600  # write last_seen at most this often per session


def valid_sid(sid: str | None) -> bool:
    return bool(sid) and SID_RE.match(sid) is not None


class Registry:
    """Session id -> ``core.Session``, created on demand from what is on disk."""

    def __init__(self, home: str | Path, *, runner: JobRunner | None = None, default_input: str | None = None,
                 default_modality: str = "rna", cache_limit_gb: float = cache.DEFAULT_LIMIT_GB,
                 threads: int | None = None, autosave: bool = True, ttl: float = TTL_SECONDS, clock=time.time):
        self.home = Path(home).resolve()
        self.root = self.home / cache.SESSIONS_DIR
        self.runner = runner or JobRunner()
        self.default_input = str(Path(default_input).resolve()) if default_input else None
        self.default_modality = default_modality
        self.cache_limit_gb, self.threads, self.autosave = cache_limit_gb, threads, autosave
        self.ttl, self.clock = ttl, clock
        self.sessions: dict[str, core.Session] = {}
        self.used: dict[str, float] = {}  # sid -> last request (memory)
        self.written: dict[str, float] = {}  # sid -> last write of last_seen
        self.downloads: dict[str, dict[str, Any]] = {}  # example downloads, shared like the files
        self._lock = threading.Lock()
        self._timer: threading.Thread | None = None

    def dir(self, sid: str) -> Path:
        return self.root / sid

    # ---- sessions ---------------------------------------------------------------------------
    def get(self, sid: str) -> core.Session:
        if not valid_sid(sid):
            raise ValueError(f"bad session id {sid!r}")
        with self._lock:
            self.used[sid] = self.clock()
            s = self.sessions.get(sid)
            if s is None:
                s = self.sessions[sid] = self._open(sid)
            return s

    def _open(self, sid: str) -> core.Session:
        d = self.dir(sid)
        s = core.Session(None, self.runner, self.autosave, self.cache_limit_gb, d, self.threads, sid=sid, home=self.home)
        s.downloads = self.downloads
        cur = self._current(d)
        if cur is None and self.default_input is None:
            return s  # the landing screen picks modality and input
        modality, input = (cur["modality"], cur["input"]) if cur else (self.default_modality, self.default_input)
        try:
            s.workflow = core.make_workflow(input, str(s.dataset_dir(modality, input)), modality=modality)
        except Exception as e:  # noqa: BLE001 - a broken saved file must not lock the browser out
            print(f"cellStudio: session {sid[:6]}: cannot reopen {input}: {e}", file=sys.stderr)
            return s
        if self.threads:
            s.workflow.settings.threads = self.threads
        if cur is not None:
            self._refresh(s.outdir)
        return s

    @staticmethod
    def _current(d: Path) -> dict[str, str] | None:
        try:
            cur = json.loads((d / core.CURRENT_FILE).read_text())
        except (OSError, ValueError):
            return None
        ok = isinstance(cur, dict) and all(isinstance(cur.get(k), str) for k in ("modality", "input"))
        return cur if ok else None

    def _refresh(self, outdir: Path) -> None:
        """A returning session: its current results count as used now (rule: the active chain stays fresh)."""
        with cache.LOCK:
            for d in [outdir, *(c for c in cache._subdirs(outdir))]:
                try:
                    links = [p for p in d.iterdir() if p.is_symlink()]
                except OSError:
                    continue
                for p in links:
                    target = Path(os.path.realpath(p))
                    if target.parent.parent == self.home / cache.CACHE_DIR:
                        cache.touch(target.parent)

    def seen(self, sid: str) -> None:
        """A user request of ``sid``: its folder's ``last_seen`` (what the 30-day expiry reads)."""
        if not valid_sid(sid):
            return
        now = self.clock()
        if now - self.written.get(sid, 0.0) < SEEN_EVERY:
            return
        d = self.dir(sid)
        if not d.is_dir():  # nothing saved yet (e.g. a client that only reads); no folder for it
            return
        self.written[sid] = now
        try:
            (d / SEEN_FILE).touch()
            os.utime(d / SEEN_FILE, (now, now))
        except OSError:
            pass

    def last_seen(self, sid: str) -> float:
        d = self.dir(sid)
        for p in (d / SEEN_FILE, d):
            try:
                return p.stat().st_mtime
            except OSError:
                continue
        return 0.0

    # ---- expiry -----------------------------------------------------------------------------
    def sweep(self) -> dict[str, Any]:
        """Delete expired sessions and then cache entries nobody links to (30 days unused, or above the cap)."""
        now = self.clock()
        expired = []
        with self._lock:
            for sid in [s for s, t in self.used.items() if now - t > MEMORY_SECONDS]:
                if not self.runner.busy(sid):
                    self.sessions.pop(sid, None)
                    self.used.pop(sid, None)
                    self.runner.forget(sid)
        try:
            sids = [p.name for p in self.root.iterdir() if p.is_dir()]
        except OSError:
            sids = []
        for sid in sids:
            if now - self.last_seen(sid) <= self.ttl or self.runner.busy(sid):
                continue
            with self._lock:
                if now - self.used.get(sid, 0.0) <= self.ttl:  # seen in memory meanwhile
                    continue
                self.sessions.pop(sid, None)
                self.written.pop(sid, None)
            self.runner.forget(sid)
            with cache.LOCK:
                shutil.rmtree(self.dir(sid), ignore_errors=True)
            expired.append(sid)
        freed = 0
        if self.cache_limit_gb > 0:
            with cache.LOCK:
                freed = cache.evict(self.home, int(self.cache_limit_gb * 1e9), max_age=self.ttl, now=now)
        if expired or freed:
            print(f"cellStudio: sweep: {len(expired)} expired session(s), {freed / 1e9:.2f} GB of cache freed",
                  file=sys.stderr)
        return dict(expired=expired, freed_bytes=freed)

    def start(self, every: float = SWEEP_SECONDS) -> None:
        """Server start: delete half-built cache entries of a killed server, sweep now and then every hour."""
        with cache.LOCK:
            cache.sweep_tmp(self.home)

        def loop():
            while True:
                try:
                    self.sweep()
                except Exception as e:  # noqa: BLE001 - the server stays up; the next sweep retries
                    print(f"cellStudio: sweep failed: {e}", file=sys.stderr)
                time.sleep(every)

        if self._timer is None:
            self._timer = threading.Thread(target=loop, daemon=True, name="sessions-sweep")
            self._timer.start()
