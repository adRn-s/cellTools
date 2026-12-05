"""cellFragCoverage-atac: wrapper that locates and calls the Rust binary."""
import subprocess
import sys

from cellTools._bin import find_binary


def _find():
    return find_binary("cellFragCoverage-atac-rs")


def main():
    r = subprocess.run([_find()] + sys.argv[1:], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
