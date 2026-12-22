"""Locate a Rust `*-rs` binary for the Python wrappers.

Search order: the ``CELLTOOLS_BIN_DIR`` environment variable, then ``PATH``,
then the source tree (``rust/target/release`` next to ``src/``).
"""

import os
import shutil
import sys
from pathlib import Path

ENV_VAR = "CELLTOOLS_BIN_DIR"
_SOURCE_BIN_DIR = Path(__file__).resolve().parents[2] / "rust" / "target" / "release"


def find_binary(name: str) -> str:
    """Return the path to binary ``name`` or exit with an error naming the places searched."""
    tried = []

    env_dir = os.environ.get(ENV_VAR)
    if env_dir:
        candidate = Path(env_dir) / name
        if candidate.is_file():
            return str(candidate)
        tried.append(f"${ENV_VAR}={env_dir} ({candidate} missing)")
    else:
        tried.append(f"${ENV_VAR} (unset)")

    on_path = shutil.which(name)
    if on_path:
        return on_path
    tried.append("PATH (not found)")

    candidate = _SOURCE_BIN_DIR / name
    if candidate.is_file():
        return str(candidate)
    tried.append(f"{candidate} (not built)")

    sys.exit(
        f"Error: binary '{name}' not found. Searched: {'; '.join(tried)}. "
        "Build it with 'cargo build --release --manifest-path rust/Cargo.toml' "
        f"or point {ENV_VAR} at a directory containing it."
    )
