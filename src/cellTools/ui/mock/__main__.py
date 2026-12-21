"""``python -m cellTools.ui.mock``: serve the frontend against the mock API."""
import argparse
import tempfile

from .server import App, serve


def main() -> None:
    ap = argparse.ArgumentParser(prog="python -m cellTools.ui.mock", description=__doc__)
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--preset", choices=["fresh", "qc", "all"], default="fresh",
                    help="fresh: nothing run; qc: input fingerprinted and QC run; all: every phase run, "
                         "qc and features locked")
    ap.add_argument("--cells", type=int, default=0,
                    help="resample the real cells to this many (e.g. 100000) to test performance")
    ap.add_argument("--speed", type=float, default=1.0, help="speed of fake jobs (default 1)")
    ap.add_argument("--input", default="data/pbmc_rna10k/pbmc_10k_v3_filtered_feature_bc_matrix.h5")
    ap.add_argument("--outdir", default=tempfile.gettempdir() + "/cellstudio-mock")
    a = ap.parse_args()
    serve(a.host, a.port, App(a.input, a.outdir, a.preset, a.cells, a.speed))


main()
