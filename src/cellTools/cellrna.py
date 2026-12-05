"""cellRNA: gene filter, normalization, HVG and PCA for 10x GEX data.

Runs the cellRNA-rs binary, which writes an AnnData Zarr store directly. Cell QC
is a separate step: run cellQC-rna first and pass its table with ``--qc``.
"""
import subprocess
import sys

from cellTools._bin import find_binary


def _find():
    return find_binary("cellRNA-rs")


def main(argv=None):
    """Forward argv to cellRNA-rs; exit codes (incl. 2 for zero passing cells) propagate."""
    argv = sys.argv[1:] if argv is None else list(argv)
    r = subprocess.run([_find(), *argv], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
