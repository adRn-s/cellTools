import sys
import subprocess
from pathlib import Path

def main():
    bin_path = Path(__file__).resolve().parents[2] / "rust" / "target" / "release" / "scNeighbors-rs"
    if not bin_path.exists():
        sys.stderr.write(f"Error: scNeighbors-rs binary not found at {bin_path}. Run cargo build --release first.\n")
        sys.exit(1)
    res = subprocess.run([str(bin_path)] + sys.argv[1:])
    sys.exit(res.returncode)

if __name__ == "__main__":
    main()
