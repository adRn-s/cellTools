"""scFragCoverage: wrapper that locates and calls the Rust binary."""
import shutil
import subprocess
import sys
from pathlib import Path


def _find():
    p = shutil.which("scFragCoverage-rs")
    if p:
        return p

    root = Path(__file__).resolve().parents[2]
    for path in [
        root / "rust" / "target" / "release" / "scFragCoverage-rs",
        root / "rust" / "target" / "debug" / "scFragCoverage-rs",
    ]:
        if path.exists():
            return str(path)

    sys.exit(
        "Error: 'scFragCoverage-rs' binary not found. "
        "Build it with 'cargo build --release --manifest-path rust/Cargo.toml'."
    )


def main():
    r = subprocess.run([_find()] + sys.argv[1:], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
