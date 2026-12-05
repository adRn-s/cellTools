"""cellAlignmentSieve-atac: wrapper that locates and calls the Rust binary."""
import subprocess
import sys

from cellTools._bin import find_binary


def _find():
    return find_binary("cellAlignmentSieve-atac-rs")


def main():
    cmd = _find()
    # Invoke binary and forward all arguments
    r = subprocess.run([cmd] + sys.argv[1:], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
