"""scCountMatrix: wrapper that locates and calls the Rust binary."""
import shutil
import subprocess
import sys
from pathlib import Path


def _find():
    # 1. Check PATH
    p = shutil.which("scCountMatrix-rs")
    if p:
        return p
    
    # 2. Check local dev paths (relative to .../src/scdeeptools/)
    root = Path(__file__).resolve().parents[2]
    for path in [
        root / "rust" / "target" / "release" / "scCountMatrix-rs",
        root / "rust" / "target" / "debug" / "scCountMatrix-rs",
    ]:
        if path.exists():
            return str(path)
    
    sys.exit(
        "Error: 'scCountMatrix-rs' binary not found. "
        "Build it with 'cargo build --release --manifest-path rust/Cargo.toml'."
    )

def main():
    cmd = _find()
    # Invoke binary and forward all arguments
    r = subprocess.run([cmd] + sys.argv[1:], check=False)
    sys.exit(r.returncode)

if __name__ == "__main__":
    main()
