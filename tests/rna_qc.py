"""Helper for the scRNA tests: scRNA needs the table that scQC-rna writes, so run it first."""
import subprocess

from cellTools.scqc_rna import _find


def run_qc(h5, tsv, *flags):
    """Run scQC-rna-rs on `h5`, writing `tsv`; returns the CompletedProcess (no check)."""
    return subprocess.run([_find(), "-i", str(h5), "-o", str(tsv), *flags], check=False, capture_output=True, text=True)
