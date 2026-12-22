"""The read-only documentation behind the ``?`` panels (stdlib only: the mock server loads this file too).

Only a fixed set of files is served, named by a whitelist pattern and never joined from the URL
unchecked. Where they come from:

* an installed wheel or the container image: ``_docs/`` next to this file, a copy of the files that
  ``setup.py`` makes at build time;
* a source checkout (editable install, ``--dev``): the checkout's own ``README.md`` and ``docs/``.

``_docs/`` and the checkout have the same layout, so one resolver serves both.
"""
from __future__ import annotations

import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
# README.md, docs/doublet_tools.md, docs/cellstudio/*.md and img/*.png, docs/benchmarks/*.md; a URL path
# is relative to docs/ (README.md alone is relative to the checkout root).
ALLOWED = re.compile(
    r"^(?:README\.md|doublet_tools\.md|(?:cellstudio|benchmarks)/[A-Za-z0-9_.-]+\.md"
    r"|cellstudio/img/[A-Za-z0-9_.-]+\.png)$")
MEDIA = {".md": "text/markdown; charset=utf-8", ".png": "image/png"}


def docs_root() -> Path | None:
    """The directory that holds ``README.md`` and ``docs/``, or None when neither source exists."""
    for root in (HERE / "_docs", HERE.parents[3]):
        if (root / "docs" / "cellstudio").is_dir():
            return root
    return None


def resolve(rel: str, root: Path | None = None) -> Path | None:
    """The file for URL path ``rel`` (below /docs/), or None: not whitelisted, missing, or outside the root."""
    root = root or docs_root()
    if root is None or not ALLOWED.fullmatch(rel):
        return None
    path = root / rel if rel == "README.md" else root / "docs" / rel
    try:
        path = path.resolve(strict=True)
        path.relative_to(root.resolve())
    except (OSError, ValueError):   # missing, or a symlink out of the root
        return None
    return path if path.is_file() else None


def read(rel: str, root: Path | None = None) -> tuple[bytes, str] | None:
    """``(content, media type)`` of whitelisted file ``rel``, or None (answer 404)."""
    path = resolve(rel, root)
    return None if path is None else (path.read_bytes(), MEDIA[path.suffix])
