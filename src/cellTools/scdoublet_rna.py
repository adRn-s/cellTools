"""scDoublet-rna: Scrublet-style doublet detection on an scRNA AnnData Zarr.

Runs the scDoublet-rna-rs binary. Writes the kept cells to ``<output>``, the removed cells to
``<output stem>.doublets.zarr`` and per-cell scores to ``<output stem>.doublet_scores.tsv``.
"""
import subprocess
import sys

from cellTools._bin import find_binary


def _find():
    return find_binary("scDoublet-rna-rs")


def main(argv=None):
    """Forward argv to scDoublet-rna-rs; its exit code propagates."""
    argv = sys.argv[1:] if argv is None else list(argv)
    r = subprocess.run([_find(), *argv], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
