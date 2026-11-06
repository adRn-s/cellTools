#!/usr/bin/env python3
"""Wrapper that calls the scSplit-rs binary, exposing Python-callable helpers for tests."""
import subprocess
import sys
from pathlib import Path


def _safe(name: str) -> str:
    """Make a cluster label safe as a file name: keep ASCII alphanumerics and -_. else _."""
    return "".join(c if (c.isascii() and c.isalnum()) or c in "-_." else "_" for c in name)


def read_clusters(path: str | Path) -> dict[str, str]:
    """Read a headerless barcode<TAB>cluster TSV; skip blank/#; last wins; check collisions."""
    out = {}
    with open(path, newline="") as fh:
        for row in fh:
            row = row.rstrip("\n\r")
            if not row or row.startswith("#"):
                continue
            parts = row.split("\t")
            if len(parts) != 2:
                raise ValueError(f"{path}: expected 2 columns, got {len(parts)}: {parts}")
            out[parts[0]] = parts[1]
    seen = {}
    for cl in set(out.values()):
        other = seen.setdefault(_safe(cl), cl)
        if other != cl:
            raise ValueError(f"{path}: clusters {other!r} and {cl!r} both map to file name {_safe(cl)!r}")
    return out


def raise_nofile(n_clusters: int) -> int:
    """Raise the soft open-file limit to the hard limit; return the new soft limit."""
    import resource

    FD_RESERVE = 64
    need = n_clusters + FD_RESERVE
    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    if hard != resource.RLIM_INFINITY and need > hard:
        sys.exit(
            f"{n_clusters} clusters need ~{need} open files but the hard limit is {hard}; "
            "ask an admin to raise it (ulimit -Hn) or merge clusters"
        )
    if soft != resource.RLIM_INFINITY and soft < need:
        soft = hard if hard != resource.RLIM_INFINITY else need
        resource.setrlimit(resource.RLIMIT_NOFILE, (soft, hard))
    return soft


def main(argv: list[str] | None = None) -> int:
    if argv is None:
        argv = sys.argv[1:]

    # Find the Rust binary
    bin_path = Path(__file__).parent.parent.parent / "rust" / "target" / "release" / "scSplit-rs"
    if not bin_path.exists():
        result = subprocess.run(
            ["cargo", "build", "--release", "--bin", "scSplit-rs"],
            cwd=Path(__file__).parent.parent.parent / "rust",
            check=False,
            capture_output=True,
        )
        if result.returncode != 0:
            print(f"Failed to build scSplit-rs: {result.stderr.decode()}", file=sys.stderr)
            return 1
        if not bin_path.exists():
            print(f"scSplit-rs binary not found at {bin_path}", file=sys.stderr)
            return 1

    cmd = [str(bin_path)] + argv
    result = subprocess.run(cmd, check=False, capture_output=True)
    if result.stdout:
        print(result.stdout.decode(), end="")
    if result.stderr:
        print(result.stderr.decode(), end="", file=sys.stderr)
    if result.returncode != 0:
        # Extract error message for SystemExit
        stderr_text = result.stderr.decode()
        raise SystemExit(stderr_text)
    return result.returncode


if __name__ == "__main__":
    sys.exit(main())