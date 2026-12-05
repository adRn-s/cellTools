"""Helper for the cellRNA tests: cellRNA reads the store that cellQC-rna writes, so run it first."""
import subprocess

from cellTools.cellqc_rna import _find


def run_qc(h5, store, *flags):
    """Run cellQC-rna-rs on `h5`, writing the zarr `store` (cellRNA's input); returns the CompletedProcess (no check)."""
    return subprocess.run([_find(), "-i", str(h5), "-o", str(store), *flags], check=False, capture_output=True, text=True)
