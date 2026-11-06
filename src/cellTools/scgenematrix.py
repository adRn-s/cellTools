#!/usr/bin/env python3
"""Wrapper that calls the scGeneMatrix-rs binary, exposing Python-callable helpers for tests."""
import subprocess
import sys
from pathlib import Path


def find_binary(name: str) -> Path:
    """Find a Rust binary in target/release next to this file."""
    here = Path(__file__).resolve().parent
    candidate = here / ".." / ".." / "rust" / "target" / "release" / name
    if candidate.exists():
        return candidate
    # Fallback: on PATH
    which = subprocess.run(["which", name], capture_output=True, text=True)
    if which.returncode == 0:
        return Path(which.stdout.strip())
    sys.exit(f"Binary {name} not found in {candidate.parent} or PATH")


def main(argv: list[str] | None = None) -> int:
    if argv is None:
        argv = sys.argv[1:]

    binary = find_binary("scGeneMatrix-rs")
    cmd = [str(binary)] + argv
    try:
        return subprocess.run(cmd).returncode
    except FileNotFoundError:
        sys.exit(f"Could not execute {binary}")


if __name__ == "__main__":
    sys.exit(main())