"""``cellStudio``: serve the local web app for one input and one output directory."""
from __future__ import annotations

import argparse
import sys
import threading
import webbrowser
from pathlib import Path

LOOPBACK = ("127.0.0.1", "::1", "localhost")


def make_workflow(input: str, outdir: str, workflow: str | None = None):
    """The starting workflow: a given file, else the autosave in ``outdir``, else a new one."""
    from cellTools.workflow import Workflow

    input, outdir = str(Path(input).resolve()), str(Path(outdir).resolve())
    saved = Path(workflow) if workflow else Path(outdir) / "workflow.yaml"
    if workflow or saved.is_file():
        wf = Workflow.load(saved, input=input, outdir=outdir)
        print(f"cellStudio: workflow read from {saved}", file=sys.stderr)
        return wf
    wf = Workflow()
    wf.settings.input, wf.settings.outdir = input, outdir
    return wf


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="cellStudio", description=__doc__)
    ap.add_argument("--input", required=True, help="10x filtered_feature_bc_matrix.h5")
    ap.add_argument("--outdir", required=True, help="directory for the stage outputs and workflow.yaml")
    ap.add_argument("--workflow", help="saved workflow file to start from (default: <outdir>/workflow.yaml if present)")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--host", default="127.0.0.1", help="bind address (default: loopback only)")
    ap.add_argument("--no-browser", action="store_true", help="do not open a browser tab")
    a = ap.parse_args(argv)
    try:
        import uvicorn

        from cellTools.ui.server.app import create_app
    except ImportError as e:
        sys.exit(f"cellStudio needs the ui extra (pip install 'cellTools[ui]'): {e}")
    if a.host not in LOOPBACK:
        print(f"cellStudio: WARNING: binding {a.host}, not loopback. There is no authentication: anyone who "
              "can reach this port can run commands and read files as you.", file=sys.stderr)
    try:
        wf = make_workflow(a.input, a.outdir, a.workflow)
    except Exception as e:  # noqa: BLE001
        sys.exit(f"cellStudio: {e}")
    url = f"http://{a.host if ':' not in a.host else '[' + a.host + ']'}:{a.port}/"
    print(f"cellStudio: {url}", file=sys.stderr)
    if not a.no_browser:
        threading.Timer(1.0, webbrowser.open, (url,)).start()
    uvicorn.run(create_app(wf), host=a.host, port=a.port, log_level="warning")


if __name__ == "__main__":
    main()
