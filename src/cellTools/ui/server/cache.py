"""Content-addressed cache of phase results under ``<outdir>/cache/<name>-<key>/``.

A phase's outputs (its store, its sidecars and tables: every file ``<stem>`` or ``<stem>.*`` beside the
store) are moved into one entry after a successful run, and the visible names become relative symlinks
into the entry. Running the same parameters again relinks the entry instead of recomputing. See
``docs/cellstudio/cache.md`` for the design. Not thread-safe by itself: callers hold ``LOCK`` (one cache
may serve several browser sessions of a server, each with its own ``Session.lock``).

With browser sessions (``cellStudio --sessions``) the results of each session are shown in
``<outdir>/sessions/<sid>/<dataset>/``; those folders count as visible places too (``in_use``).
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import threading
import time
import uuid
from importlib import metadata
from pathlib import Path
from typing import Any

from cellTools.workflow import Workflow

CACHE_DIR = "cache"
MANIFEST = "entry.json"
EXPLORE = "explore"  # entry name of the cluster sweep (the others are phase names)
SESSIONS_DIR = "sessions"  # <outdir>/sessions/<sid>/<dataset>/: the visible results of browser sessions
DEFAULT_LIMIT_GB = 10.0
LOCK = threading.RLock()


# ---- key ---------------------------------------------------------------------------------------
def _version(name: str) -> str:
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return ""


def _binary_stamp(binary: str | None, env: dict[str, str]) -> str:
    """Size and mtime of the Rust binary file ``binary``: a rebuild without a version bump must not serve
    old results. Empty when none is given (the umap-learn engine) or the binary is not found."""
    if not binary:
        return ""
    for d in (env.get("CELLTOOLS_BIN_DIR"), *env.get("PATH", "").split(os.pathsep)):
        if d and os.path.isfile(p := os.path.join(d, binary)) and os.access(p, os.X_OK):
            st = os.stat(p)
            return f"{st.st_size}:{st.st_mtime_ns}"
    return ""


def _input_identity(wf: Workflow) -> str:
    """The input's contents (its fingerprint); without one, its size and mtime, so a file replaced in
    place is not mistaken for the old one. Never the path alone."""
    s = wf.settings
    if s.input_sha256:
        return s.input_sha256
    try:
        st = os.stat(s.input)
    except OSError:
        return ""
    return f"stat:{st.st_size}:{st.st_mtime_ns}"


def key(wf: Workflow, name: str, env: dict[str, str]) -> str:
    """Cache key of the phase ``name``, or of the cluster sweep (``EXPLORE``). It extends
    ``Workflow.params_hash`` (parameters as written, seed, upstream) with the input's identity and the
    versions of the code that computes the result."""
    if name == EXPLORE:
        what: dict[str, Any] = {"explore": wf.explore.cluster.model_dump(), "seed": wf.settings.seed,
                                "graph": wf.params_hash("graph")}
        tool = wf.profile.tools["cluster"]
    else:
        what = {"params": wf.params_hash(name)}
        tool = wf.profile.tools.get(name)
    binary = f"{tool}-rs" if tool else None
    learn = name == "umap" and wf.umap.engine == "umap-learn"
    if name == "umap" and wf.umap.engine == "umapx":
        binary = "umapx"
    payload = {"name": name, **what, "input": _input_identity(wf), "cellTools": _version("cellTools"),
               "umap-learn": _version("umap-learn") if learn else "", "binary": _binary_stamp(binary, env)}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, default=str).encode()).hexdigest()[:20]


def usable(wf: Workflow, name: str) -> bool:
    """A result is only comparable to its key when what it was computed from is current."""
    return all(wf.is_current(p) for p in (["graph"] if name == EXPLORE else wf.upstream(name)))


# ---- layout ------------------------------------------------------------------------------------
def cache_root(outdir: Path) -> Path:
    return outdir / CACHE_DIR


def entry_dir(outdir: Path, name: str, k: str) -> Path:
    return cache_root(outdir) / f"{name}-{k}"


def outputs(output: Path) -> list[Path]:
    """Everything beside ``output`` that belongs to it: ``<stem>`` and ``<stem>.*`` (store, tables, sidecars)."""
    stem = output.name.removesuffix(".zarr").removesuffix(".tsv")
    try:
        names = os.listdir(output.parent)
    except FileNotFoundError:
        return []
    return [output.parent / n for n in sorted(names) if n == output.name or n.startswith(stem + ".")]


def _measure(path: Path) -> tuple[int, int]:
    """(files, bytes) under ``path``; a plain file counts as one."""
    if not path.is_dir() or path.is_symlink():
        return 1, path.lstat().st_size
    files = size = 0
    for root, _, fnames in os.walk(path):
        for f in fnames:
            files += 1
            size += os.lstat(os.path.join(root, f)).st_size
    return files, size


def _remove(path: Path) -> None:
    if path.is_symlink() or path.is_file():
        path.unlink()
    elif path.is_dir():
        shutil.rmtree(path)


def _manifest(entry: Path) -> dict[str, Any] | None:
    try:
        m = json.loads((entry / MANIFEST).read_text())
    except (OSError, ValueError):
        return None
    return m if isinstance(m, dict) and isinstance(m.get("names"), list) else None


def entries(outdir: Path) -> list[Path]:
    root = cache_root(outdir)
    if not root.is_dir():
        return []
    return [e for e in sorted(root.iterdir()) if not e.name.startswith(".") and (e / MANIFEST).is_file()]


def _subdirs(d: Path) -> list[Path]:
    try:
        return [c for c in sorted(d.iterdir()) if c.is_dir() and not c.is_symlink()]
    except OSError:  # removed meanwhile (an expired session)
        return []


def _shown_in(d: Path) -> list[Path]:
    """``d`` and each folder directly in it (``explore``, ``rna``, ``atac``, ``wnn``...)."""
    return [d, *(c for c in _subdirs(d) if c.name not in (CACHE_DIR, SESSIONS_DIR))]


def _visible_dirs(outdir: Path) -> list[Path]:
    """Where results are shown: the outdir and each folder directly in it, and the same for every
    dataset folder of every browser session (``<outdir>/sessions/<sid>/<dataset>/``)."""
    if not outdir.is_dir():
        return []
    out = _shown_in(outdir)
    for sess in _subdirs(outdir / SESSIONS_DIR):
        for ds in _subdirs(sess):
            out += _shown_in(ds)
    return out


def in_use(outdir: Path) -> set[str]:
    """Names of the entries a visible symlink points into (the current results): never evicted."""
    used: set[str] = set()
    for d in _visible_dirs(outdir):
        try:
            found = list(d.iterdir())
        except OSError:
            continue
        for p in found:
            if p.is_symlink():
                target = Path(os.path.realpath(p))
                if target.parent.parent.name == CACHE_DIR:
                    used.add(target.parent.name)
    return used


# ---- read side ---------------------------------------------------------------------------------
def has(outdir: Path, name: str, k: str) -> bool:
    """Cheap test for the UI: an entry with a manifest exists (``lookup`` checks the content)."""
    return (entry_dir(outdir, name, k) / MANIFEST).is_file()


def lookup(outdir: Path, name: str, k: str) -> Path | None:
    """The entry, if complete: manifest present, every named file there, file count and bytes as stored.
    An entry that fails is deleted, so it is never served and the next run rebuilds it."""
    entry = entry_dir(outdir, name, k)
    m = _manifest(entry)
    if m is None:
        return None
    try:
        files = size = 0
        for n in m["names"]:
            f, b = _measure(entry / n)
            files, size = files + f, size + b
        ok = (files, size) == (m["files"], m["bytes"])
    except (OSError, KeyError):
        ok = False
    if not ok:
        shutil.rmtree(entry, ignore_errors=True)
        return None
    os.utime(entry / MANIFEST)  # LRU stamp
    return entry


def created(entry: Path) -> str:
    return (_manifest(entry) or {}).get("created", "")


def link(entry: Path, output: Path) -> None:
    """Make the visible outputs next to ``output`` be exactly the entry's, as relative symlinks
    (a copy where the filesystem has no symlinks)."""
    names = set(_manifest(entry)["names"])
    for p in outputs(output):
        if p.name not in names:
            _remove(p)
    for n in names:
        dest, src = output.parent / n, entry / n
        tmp = output.parent / f".{n}.{uuid.uuid4().hex[:8]}"
        try:
            os.symlink(os.path.relpath(src, output.parent), tmp)
        except OSError:  # FAT/SMB: no symlinks
            _remove(dest)
            if src.is_dir():
                shutil.copytree(src, dest)
            else:
                shutil.copy2(src, dest)
            continue
        if dest.exists() and not dest.is_symlink():
            _remove(dest)
        os.replace(tmp, dest)


# ---- write side --------------------------------------------------------------------------------
def detach(output: Path) -> None:
    """Remove the symlinks among a stage's outputs before the tool runs, so it never writes through
    one into a cache entry. Real files and directories stay for the tool to overwrite."""
    for p in outputs(output):
        if p.is_symlink():
            p.unlink()


def store(outdir: Path, name: str, k: str, output: Path, limit: int) -> Path:
    """Move the freshly computed outputs beside ``output`` into the entry and link them back; then
    evict down to ``limit`` bytes. The entry is built under a temporary name and renamed on success."""
    found = [p for p in outputs(output) if not p.is_symlink()]
    root = cache_root(outdir)
    root.mkdir(exist_ok=True)
    tmp = root / f".tmp-{name}-{k}-{uuid.uuid4().hex[:8]}"
    tmp.mkdir()
    try:
        for p in found:
            os.rename(p, tmp / p.name)
        files = size = 0
        for p in found:
            f, b = _measure(tmp / p.name)
            files, size = files + f, size + b
        (tmp / MANIFEST).write_text(json.dumps(
            {"key": k, "name": name, "names": [p.name for p in found], "files": files, "bytes": size,
             "created": time.strftime("%Y-%m-%d %H:%M:%S")}))
        final = entry_dir(outdir, name, k)
        if final.exists():  # an explicit re-run of a cached result replaces it
            shutil.rmtree(final)
        os.rename(tmp, final)
    except BaseException:
        for p in found:  # give the outputs back to their place before failing
            if (tmp / p.name).exists() and not p.exists():
                os.rename(tmp / p.name, p)
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    link(final, output)
    evict(outdir, limit)
    return final


def sweep_tmp(outdir: Path) -> None:
    """Delete half-built entries (a killed server); the cache is never read while a job runs."""
    root = cache_root(outdir)
    if root.is_dir():
        for p in root.iterdir():
            if p.name.startswith(".tmp-"):
                shutil.rmtree(p, ignore_errors=True)


# ---- size management ---------------------------------------------------------------------------
def _size(entry: Path) -> int:
    return int((_manifest(entry) or {}).get("bytes", 0))


def info(outdir: Path, limit: int) -> dict[str, Any]:
    es = entries(outdir)
    used = in_use(outdir)
    return {"enabled": limit > 0, "limit_bytes": limit, "entries": len(es),
            "bytes": sum(_size(e) for e in es), "in_use_bytes": sum(_size(e) for e in es if e.name in used)}


def last_used(entry: Path) -> float:
    """When the entry was last stored, served or refreshed (the manifest's mtime)."""
    try:
        return (entry / MANIFEST).stat().st_mtime
    except OSError:
        return 0.0


def touch(entry: Path) -> None:
    """Mark the entry as used now (its result is shown again)."""
    try:
        os.utime(entry / MANIFEST)
    except OSError:
        pass


def evict(outdir: Path, limit: int, max_age: float | None = None, now: float | None = None) -> int:
    """Delete entries that no visible result links to: first those unused for more than ``max_age``
    seconds (if given), then the least recently used until the cache fits in ``limit`` bytes.
    Returns the bytes freed. Entries in use are kept, even above the cap or the age."""
    es = entries(outdir)
    total = sum(_size(e) for e in es)
    used = in_use(outdir)
    now = time.time() if now is None else now
    freed = 0
    for e in sorted((e for e in es if e.name not in used), key=last_used):
        if total <= limit and (max_age is None or now - last_used(e) <= max_age):
            continue
        s = _size(e)
        shutil.rmtree(e, ignore_errors=True)
        total, freed = total - s, freed + s
    return freed


def clear(outdir: Path) -> int:
    """Empty the cache. Results currently shown are not lost: their files move back to the visible
    place as plain files. Returns the bytes the cache held."""
    freed = 0
    for e in entries(outdir):
        freed += _size(e)
        for n in (_manifest(e) or {}).get("names", []):
            for d in _visible_dirs(outdir):
                vis = d / n
                if vis.is_symlink() and os.path.realpath(vis) == os.path.realpath(e / n):
                    vis.unlink()
                    os.rename(e / n, vis)
                    break
        shutil.rmtree(e)
    return freed
