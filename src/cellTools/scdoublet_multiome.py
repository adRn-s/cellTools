"""scDoublet-multiome: combine scDoublet-rna and scDoublet-atac calls of the same cells.

Runs the scDoublet-multiome-rs binary. Joins the two ``doublet_scores.tsv`` files on barcode, writes
the combined table to ``--output`` and can split the RNA and ATAC stores by the combined call.
"""
import subprocess
import sys

from cellTools._bin import find_binary


def _find():
    return find_binary("scDoublet-multiome-rs")


def main(argv=None):
    """Forward argv to scDoublet-multiome-rs; its exit code propagates."""
    argv = sys.argv[1:] if argv is None else list(argv)
    r = subprocess.run([_find(), *argv], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
