"""scRNA: RNA QC, normalization, HVG and PCA for 10x GEX data.

Runs the scRNA-rs binary, which writes an AnnData Zarr store directly and a
per-barcode QC table to ``<output>.qc.tsv``.
"""
import subprocess
import sys

from cellTools._bin import find_binary


def _find():
    return find_binary("scRNA-rs")


def main(argv=None):
    """Forward argv to scRNA-rs; exit codes (incl. 2 for zero passing cells) propagate."""
    argv = sys.argv[1:] if argv is None else list(argv)
    r = subprocess.run([_find(), *argv], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
