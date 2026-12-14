"""Content fingerprint of the raw input: the first step of an analysis, for reproducibility."""
from __future__ import annotations

import hashlib
from pathlib import Path

CHUNK = 8 * 1024 * 1024


def file_fingerprint(path: str | Path) -> tuple[str, int]:
    """sha256 (hex) and size in bytes of the file's contents, read in chunks."""
    h, size = hashlib.sha256(), 0
    with open(path, "rb") as f:
        while chunk := f.read(CHUNK):
            h.update(chunk)
            size += len(chunk)
    return h.hexdigest(), size
