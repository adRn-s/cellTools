"""One-job-at-a-time runner: subprocesses in their own process group, output kept as SSE events.

Jobs wait in one queue for the whole server and run one after the other; each owner (a browser
session) has at most one job queued or running."""
from __future__ import annotations

import datetime as dt
import os
import queue
import shutil
import signal
import subprocess
import sys
import threading
import time
import uuid
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any

TERMINAL = ("done", "failed", "cancelled")
KILL_GRACE = 3.0  # seconds between SIGTERM and SIGKILL of a cancelled job


class BusyError(RuntimeError):
    """A job is already queued or running."""


@dataclass
class Step:
    """One command of a job. ``replace`` is a directory the step regenerates: removed first."""

    argv: list[str]
    replace: str | None = None


def _now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def tool_env() -> dict[str, str]:
    """The environment of the tools: the console scripts next to this interpreter come first."""
    env = {k: v for k, v in os.environ.items() if k != "CELLSTUDIO_PROXY_TOKEN"}  # tools never need the proxy secret
    env["PATH"] = os.path.dirname(sys.executable) + os.pathsep + env.get("PATH", "")
    return env


class Job:
    def __init__(self, kind: str, phase: str | None, steps: list[Step],
                 on_success: Callable[[Job], None] | None = None, logfile: Path | None = None,
                 owner: str | None = None):
        self.id = uuid.uuid4().hex[:12]
        self.owner = owner
        self.position = 0  # place in the queue while queued (1 = next); 0 otherwise
        self.kind, self.phase, self.steps, self.on_success = kind, phase, steps, on_success
        self.state, self.exit = "queued", None
        self.started = self.finished = None
        self.started_ts = 0.0
        self.lines: list[str] = []
        self.events: list[dict[str, Any]] = [dict(type="state", state="queued")]
        self.cond = threading.Condition()
        self.proc: subprocess.Popen | None = None
        self.cancel_requested = False
        self.logfile, self._fh = logfile, None  # the output also goes to this file (the last job of a phase)

    def info(self) -> dict[str, Any]:
        return dict(id=self.id, kind=self.kind, state=self.state, exit=self.exit, phase=self.phase,
                    started=self.started, finished=self.finished,
                    position=self.position if self.state == "queued" else 0)

    def set_position(self, n: int) -> None:
        """Place in the queue (1 = next, 0 = not waiting); a change is an event for the UI."""
        with self.cond:
            if n == self.position:
                return
            self.position = n
            if self.state == "queued":
                self.events.append(dict(type="position", position=n))
                self.cond.notify_all()

    def log(self, line: str) -> None:
        with self.cond:
            self.lines.append(line)
            self.events.append(dict(type="log", line=line))
            if self._fh:
                self._fh.write(line + "\n")
            self.cond.notify_all()

    def set_state(self, state: str) -> None:
        with self.cond:
            if self.state in TERMINAL:
                return
            if state == "running":
                self.started = _now()
            if state in TERMINAL:
                self.finished = _now()
            self.state = state
            self.events.append(dict(type="state", state=state))
            self.cond.notify_all()

    def stream(self, heartbeat: float = 15.0) -> Iterator[dict[str, Any] | None]:
        """Events from the start, then new ones until a terminal state; ``None`` = idle heartbeat."""
        i = 0
        while True:
            with self.cond:
                if i >= len(self.events) and self.state not in TERMINAL:
                    self.cond.wait(heartbeat)
                batch = self.events[i:]
                finished = self.state in TERMINAL and i + len(batch) >= len(self.events)
            i += len(batch)
            yield from batch
            if finished:
                return
            if not batch:
                yield None

    def cancel(self) -> None:
        with self.cond:
            self.cancel_requested = True
            proc = self.proc
            if self.state == "queued":  # never started: the worker skips it
                self.exit = None
                self.set_state("cancelled")
                return
        if proc is not None and proc.poll() is None:
            _killpg(proc, signal.SIGTERM)
            threading.Timer(KILL_GRACE, _killpg, (proc, signal.SIGKILL)).start()

    # ---- the worker thread ------------------------------------------------------------------
    def run(self, env: dict[str, str]) -> None:
        if self.state in TERMINAL:  # cancelled while queued
            return
        if self.logfile:
            self.logfile.parent.mkdir(parents=True, exist_ok=True)
            self._fh = self.logfile.open("w", buffering=1)  # line-buffered: readable while the job runs
        try:
            self._run(env)
        finally:
            if self._fh:
                self._fh.close()

    def _run(self, env: dict[str, str]) -> None:
        self.set_state("running")
        self.started_ts = time.time()
        rc = 0
        try:
            for step in self.steps:
                if self.cancel_requested:
                    break
                rc = self._run_step(step, env)
                if rc != 0:
                    break
            self.exit = rc
            if self.cancel_requested:
                self.set_state("cancelled")
            elif rc != 0:
                self.set_state("failed")
            else:
                if self.on_success:
                    self.on_success(self)
                self.set_state("done")
        except Exception as e:  # noqa: BLE001 - the job reports it, the server stays up
            self.log(f"error: {e}")
            self.exit = rc if rc else 1
            self.set_state("cancelled" if self.cancel_requested else "failed")

    def _run_step(self, step: Step, env: dict[str, str]) -> int:
        if step.replace and os.path.isdir(step.replace):
            self.log(f"(replacing {step.replace})")
            shutil.rmtree(step.replace)
        self.log("$ " + " ".join(step.argv))
        try:
            proc = subprocess.Popen(step.argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                    errors="replace", bufsize=1, env=env, start_new_session=True)
        except OSError as e:
            self.log(f"cannot start {step.argv[0]}: {e}")
            return 127
        with self.cond:
            self.proc = proc
        if self.cancel_requested:  # cancel arrived before the process existed
            _killpg(proc, signal.SIGTERM)
        for line in proc.stdout:  # universal newlines: progress bars with \r come as lines
            self.log(line.rstrip("\n"))
        return proc.wait()


def _killpg(proc: subprocess.Popen, sig: int) -> None:
    try:
        os.killpg(proc.pid, sig)  # start_new_session: the group id is the pid
    except (ProcessLookupError, PermissionError):
        pass


class JobRunner:
    """Runs jobs one at a time, first come first served, in a worker thread of its own.

    ``submit`` refuses a second job of the same owner while one is queued or running (``BusyError``);
    jobs of other owners wait in the queue (``Job.position``)."""

    def __init__(self, env: dict[str, str] | None = None):
        self.env = env or tool_env()
        self.jobs: dict[str, Job] = {}
        self._lock = threading.Lock()
        self._queue: queue.Queue[Job] = queue.Queue()
        self._pending: list[Job] = []  # queued, in order
        self._worker: threading.Thread | None = None

    def busy(self, owner: str | None = None) -> bool:
        """A job of ``owner`` is queued or running."""
        return self.active(owner) is not None

    def active(self, owner: str | None = None) -> Job | None:
        """The queued or running job of ``owner``, if any."""
        with self._lock:
            return next((j for j in self.jobs.values() if j.owner == owner and j.state not in TERMINAL), None)

    def running(self) -> int:
        """How many jobs are queued or running, of all owners."""
        with self._lock:
            return sum(j.state not in TERMINAL for j in self.jobs.values())

    def submit(self, kind: str, phase: str | None, steps: list[Step],
               on_success: Callable[[Job], None] | None = None, logfile: Path | None = None,
               owner: str | None = None) -> Job:
        with self._lock:
            if any(j.owner == owner and j.state not in TERMINAL for j in self.jobs.values()):
                raise BusyError("a job is already running; wait for it or cancel it")
            job = Job(kind, phase, steps, on_success, logfile, owner)
            self.jobs[job.id] = job
            self._pending.append(job)
            self._renumber()
            if self._worker is None or not self._worker.is_alive():
                self._worker = threading.Thread(target=self._work, daemon=True, name="jobs")
                self._worker.start()
        self._queue.put(job)
        return job

    def _renumber(self) -> None:
        self._pending = [j for j in self._pending if j.state == "queued"]
        for i, j in enumerate(self._pending, 1):
            j.set_position(i)

    def _work(self) -> None:
        while True:
            job = self._queue.get()
            with self._lock:
                if job in self._pending:
                    self._pending.remove(job)
                self._renumber()
            job.set_position(0)
            try:
                job.run(self.env)
            except Exception as e:  # noqa: BLE001 - e.g. the log file cannot be opened; the queue goes on
                job.log(f"error: {e}")
                job.set_state("failed")

    def get(self, job_id: str, owner: str | None = None) -> Job | None:
        """The job ``job_id`` if it belongs to ``owner``."""
        job = self.jobs.get(job_id)
        return job if job is not None and job.owner == owner else None

    def cancel(self, job: Job) -> None:
        job.cancel()
        with self._lock:
            self._renumber()

    def forget(self, owner: str) -> None:
        """Drop the finished jobs of ``owner`` (a session that expired)."""
        with self._lock:
            for k in [k for k, j in self.jobs.items() if j.owner == owner and j.state in TERMINAL]:
                del self.jobs[k]
