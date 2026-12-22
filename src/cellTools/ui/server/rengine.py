"""R engines of the markers phase: which Rscript runs the MAST and edgeR tests, and whether it has the packages.

The probe is one ``Rscript --vanilla -e`` call, cached per Rscript path for ``TTL`` seconds, so the run route
can refuse a missing engine before it spawns the tool and ``GET /api/data/markers/engines`` stays cheap.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import threading
import time
from typing import Any

TTL = 60.0
PROBE_TIMEOUT = 20.0
PROBE = ('cat(R.version.string, "\\n"); for (p in c("MAST", "edgeR")) '
         'cat(p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "", "\\n")')
_R_VERSION = re.compile(r"^R version (\S+)")
_lock = threading.Lock()
_cache: dict[str, tuple[float, dict[str, Any]]] = {}


def rscript() -> str | None:
    """``CELLMARKERS_RSCRIPT`` when set (no fallback: a bad path means no R), else ``Rscript`` on PATH."""
    if "CELLMARKERS_RSCRIPT" in os.environ:
        path = os.environ["CELLMARKERS_RSCRIPT"]
        return os.path.abspath(path) if os.path.isfile(path) and os.access(path, os.X_OK) else None
    found = shutil.which("Rscript")
    return os.path.abspath(found) if found else None


def _probe(path: str) -> dict[str, Any]:
    try:
        out = subprocess.run([path, "--vanilla", "-e", PROBE], capture_output=True, text=True,
                             timeout=PROBE_TIMEOUT, check=False).stdout
    except (OSError, subprocess.TimeoutExpired):
        out = ""
    lines = out.splitlines()
    m = _R_VERSION.match(lines[0]) if lines else None
    pkgs = {}
    for line in lines[1:]:
        name, _, version = line.partition(" ")
        pkgs[name] = version.strip() or None
    return {"r": m.group(1) if m else None, "mast": pkgs.get("MAST"), "edger": pkgs.get("edgeR")}


def engines() -> dict[str, str | None]:
    """``{"rscript", "r", "mast", "edger"}``; every value None when that engine is missing (never raises)."""
    path = rscript()
    if path is None:
        return {"rscript": None, "r": None, "mast": None, "edger": None}
    now = time.monotonic()
    with _lock:
        hit = _cache.get(path)
        if hit is None or now - hit[0] > TTL:
            hit = _cache[path] = (now, _probe(path))
    return {"rscript": path, **hit[1]}


def missing(test: str) -> str | None:
    """The refusal text of contract section 10 when the engine of ``test`` is missing, else None."""
    if test == "wilcoxon":
        return None
    eng = engines()
    if test == "mast" and eng["mast"] is None:
        return "mast needs R with MAST; not available in this image"
    if test == "pseudobulk" and eng["edger"] is None:
        return "pseudobulk needs R with edgeR; not available in this image"
    return None
