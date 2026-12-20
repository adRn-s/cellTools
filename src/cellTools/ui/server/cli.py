"""``cellStudio``: serve the local web app for one input and one output directory."""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import threading
import time
import webbrowser
from pathlib import Path

from cellTools.ui.server.cache import DEFAULT_LIMIT_GB

LOOPBACK = ("127.0.0.1", "::1", "localhost")
CHILD_ENV = "CELLSTUDIO_DEV_CHILD"


def python_files() -> dict[str, int]:
    """mtimes of the ui and workflow python sources (what ``--dev`` restarts on)."""
    root = Path(__file__).resolve().parents[2]
    out = {}
    for sub in ("ui", "workflow"):
        for p in (root / sub).rglob("*.py"):
            try:
                out[str(p)] = p.stat().st_mtime_ns
            except OSError:
                pass
    return out


def supervise(argv: list[str]) -> None:
    """``--dev``: run the server as a child and restart it when a python source changes."""
    env = dict(os.environ, **{CHILD_ENV: "1"})
    cmd = [sys.executable, "-m", "cellTools.ui.server.cli", *argv]
    seen, child = python_files(), subprocess.Popen(cmd, env=env)
    try:
        while True:
            time.sleep(0.5)
            now = python_files()
            if now != seen:
                seen = now
                print("cellStudio --dev: python source changed, restarting", file=sys.stderr)
                child.terminate()
                child.wait()
                child = subprocess.Popen(cmd, env=env)
            elif child.poll() is not None:
                sys.exit(child.returncode)
    except KeyboardInterrupt:
        child.terminate()
        child.wait()


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="cellStudio", description=__doc__)
    ap.add_argument("--input", help="input file of the RNA workflow (10x filtered_feature_bc_matrix.h5); "
                    "without it the app opens a landing screen where you pick the modality and the input")
    ap.add_argument("--outdir", required=True, help="directory for the stage outputs and workflow.yaml")
    ap.add_argument("--workflow", help="saved workflow file to start from (default: <outdir>/workflow.yaml if present)")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--host", default="127.0.0.1", help="bind address (default: loopback only)")
    ap.add_argument("--no-browser", action="store_true", help="do not open a browser tab")
    ap.add_argument("--threads", type=int, help="threads per tool run (machine-specific, never saved in the "
                    "workflow; default: the workflow setting, 4)")
    ap.add_argument("--allow-remote", action="store_true",
                    default=os.environ.get("CELLSTUDIO_ALLOW_REMOTE") == "1",
                    help="no warning for a non-loopback --host (e.g. in a container whose port is "
                         "published to loopback or behind an authenticating proxy; env CELLSTUDIO_ALLOW_REMOTE=1)")
    ap.add_argument("--cache-size", type=float, default=DEFAULT_LIMIT_GB, metavar="GB",
                    help="size cap of <outdir>/cache, where results of earlier parameters are kept for reuse "
                         f"(default: {DEFAULT_LIMIT_GB:g}; 0 switches the cache off)")
    ap.add_argument("--sessions", action="store_true",
                    help="shared server: each browser gets its own analysis (cookie, kept 30 days after the last "
                         "visit) in <outdir>/sessions/, all starting from --input; the cache and the job queue "
                         "are shared")
    ap.add_argument("--dev", action="store_true",
                    help="development: uncached static files, browser reload when they change, "
                         "restart on python source changes")
    argv = sys.argv[1:] if argv is None else list(argv)
    a = ap.parse_args(argv)
    if a.dev and os.environ.get(CHILD_ENV) != "1":
        return supervise(argv)
    try:
        import uvicorn

        from cellTools.ui.server.app import PROXY_TOKEN_ENV, create_app
        from cellTools.ui.server.core import make_workflow
    except ImportError as e:
        sys.exit(f"cellStudio needs the ui extra (pip install 'cellTools[ui]'): {e}")
    if os.environ.get(PROXY_TOKEN_ENV):
        print(f"cellStudio: requests need the X-Proxy-Token header ({PROXY_TOKEN_ENV} is set)", file=sys.stderr)
    elif a.host not in LOOPBACK and not a.allow_remote:
        print(f"cellStudio: WARNING: binding {a.host}, not loopback. There is no authentication: anyone who "
              "can reach this port can run commands and read files as you.", file=sys.stderr)
    wf = None
    if a.sessions:
        if a.workflow:
            sys.exit("cellStudio: --workflow does not go with --sessions (each browser loads its own)")
        if a.input and not Path(a.input).is_file():
            sys.exit(f"cellStudio: {a.input}: no such file")
    elif a.input:
        try:
            wf = make_workflow(a.input, a.outdir, a.workflow)
        except Exception as e:  # noqa: BLE001
            sys.exit(f"cellStudio: {e}")
        if a.threads:
            wf.settings.threads = a.threads
    elif a.workflow:
        sys.exit("cellStudio: --workflow needs --input")
    url = f"http://{a.host if ':' not in a.host else '[' + a.host + ']'}:{a.port}/"
    print(f"cellStudio: {url}", file=sys.stderr)
    if not a.no_browser and os.environ.get(CHILD_ENV) != "1":
        threading.Timer(1.0, webbrowser.open, (url,)).start()
    app = create_app(wf, outdir=a.outdir, threads=a.threads, dev=a.dev, cache_size_gb=a.cache_size,
                     sessions=a.sessions, default_input=a.input if a.sessions else None)
    uvicorn.run(app, host=a.host, port=a.port, log_level="warning")


if __name__ == "__main__":
    main()
