"""Helper for the scRNA tests: scRNA reads the store that scQC-rna writes, so run it first."""
import subprocess

from cellTools.scqc_rna import _find


def run_qc(h5, store, *flags):
    """Run scQC-rna-rs on `h5`, writing the zarr `store` (scRNA's input); returns the CompletedProcess (no check)."""
    return subprocess.run([_find(), "-i", str(h5), "-o", str(store), *flags], check=False, capture_output=True, text=True)
