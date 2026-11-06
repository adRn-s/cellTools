"""scRNA: RNA QC, normalization, HVG and PCA for 10x GEX data.

Runs the scRNA-rs binary, which writes an AnnData Zarr store directly and a
per-barcode QC table to ``<output>.qc.tsv``.
"""
import shutil
import subprocess
import sys
from pathlib import Path


def _find():
    p = shutil.which("scRNA-rs")
    if p:
        return p

    root = Path(__file__).resolve().parents[2]
    for path in [
        root / "rust" / "target" / "release" / "scRNA-rs",
        root / "rust" / "target" / "debug" / "scRNA-rs",
    ]:
        if path.exists():
            return str(path)

    sys.exit(
        "Error: 'scRNA-rs' binary not found. "
        "Build it with 'cargo build --release --manifest-path rust/Cargo.toml'."
    )


def main(argv=None):
    """Forward argv to scRNA-rs; exit codes (incl. 2 for zero passing cells) propagate."""
    argv = sys.argv[1:] if argv is None else list(argv)
    r = subprocess.run([_find(), *argv], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
