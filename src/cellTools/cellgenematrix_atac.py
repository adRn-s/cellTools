"""cellGeneMatrix-atac: wrapper that locates and calls the Rust binary."""
import subprocess
import sys

from cellTools._bin import find_binary


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    r = subprocess.run([find_binary("cellGeneMatrix-atac-rs"), *argv], check=False)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
