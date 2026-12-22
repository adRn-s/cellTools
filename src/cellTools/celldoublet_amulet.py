"""cellDoublet-amulet: AMULET-style ATAC doublet detection from a fragments file.

Runs the cellDoublet-amulet-rs binary. Counts loci covered by three or more fragments per cell, calls
doublets with a depth-aware Poisson null (BH q) and writes the kept and removed cells as two Zarr stores.
"""
import subprocess
import sys

from cellTools._bin import find_binary


def _find():
    return find_binary("cellDoublet-amulet-rs")


def main(argv=None):
    """Forward argv to cellDoublet-amulet-rs; its exit code propagates."""
    argv = sys.argv[1:] if argv is None else list(argv)
    r = subprocess.run([_find(), *argv], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
