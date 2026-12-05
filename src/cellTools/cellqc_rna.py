"""cellQC-rna: per-cell RNA QC and pass/fail gate for 10x GEX data.

Runs the cellQC-rna-rs binary, which writes a per-barcode QC table (``-o``) that
``cellRNA --qc`` reads. Exit code 2 means no cell passes.
"""
import subprocess
import sys

from cellTools._bin import find_binary


def _find():
    return find_binary("cellQC-rna-rs")


def main(argv=None):
    """Forward argv to cellQC-rna-rs; exit codes (incl. 2 for zero passing cells) propagate."""
    argv = sys.argv[1:] if argv is None else list(argv)
    r = subprocess.run([_find(), *argv], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
