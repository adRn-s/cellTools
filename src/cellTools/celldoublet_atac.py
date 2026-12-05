"""cellDoublet-atac: Scrublet-style doublet detection on an ATAC tile/peak AnnData Zarr.

Runs the cellDoublet-atac-rs binary. Writes the kept cells to ``<output>``, the removed cells to
``<output stem>.doublets.zarr`` and per-cell scores to ``<output stem>.doublet_scores.tsv``.
"""
import subprocess
import sys

from cellTools._bin import find_binary


def _find():
    return find_binary("cellDoublet-atac-rs")


def main(argv=None):
    """Forward argv to cellDoublet-atac-rs; its exit code propagates."""
    argv = sys.argv[1:] if argv is None else list(argv)
    r = subprocess.run([_find(), *argv], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
