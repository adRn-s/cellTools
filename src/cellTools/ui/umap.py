"""UMAP stage of cellStudio: a 2-D layout of obsm/X_pca with umapx (default) or umap-learn.

``engine`` is a field (``cellTools.workflow.schema.Umap.engine``); engines are in ``_ENGINES``.
``umapx`` (Rust, ``umapx`` binary found like the ``*-rs`` tools) lays out the cellNeighbors graph
and does no neighbour search, so it always reads the stored graph (``precomputed_knn`` is implied).

CLI (what the backend calls as a subprocess; prints one JSON line)::

    python -m cellTools.ui.umap STORE [--out STORE] --n-neighbors 15 --min-dist 0.5 ...
"""
from __future__ import annotations

import argparse
import json
import os
import secrets
import shutil
import subprocess
import sys
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np

ENGINES = ("umap-learn", "umapx")


def _read_pca(store, n_pcs, rep="X_pca"):
    import zarr

    g = zarr.open_group(str(store), mode="r")
    if "obsm" not in g or rep not in g["obsm"]:
        raise ValueError(f"{store}: no obsm/{rep} (run the modality's embedding stage first)")
    x = np.asarray(g["obsm"][rep][...], dtype=np.float32)
    if x.ndim != 2:
        raise ValueError(f"{store}: obsm/{rep} is not 2-D")
    if isinstance(n_pcs, str):  # auto-asymptote / auto-elbow / auto-jackstraw: the count cellRNA stored
        kind = n_pcs.removeprefix("auto-")
        if n_pcs == kind or "uns" not in g or f"pca_n_pcs_{kind}" not in g["uns"]:
            raise ValueError(f"n_pcs={n_pcs!r}: no uns/pca_n_pcs_{kind} in {store} "
                             f"(run cellRNA --select-pcs {kind})")
        n_pcs = int(np.asarray(g["uns"][f"pca_n_pcs_{kind}"][...]).reshape(-1)[0])
    if n_pcs is not None:
        if not 1 <= n_pcs <= x.shape[1]:
            raise ValueError(f"n_pcs={n_pcs} outside 1..{x.shape[1]} (columns of obsm/X_pca)")
        x = x[:, :n_pcs]
    return np.ascontiguousarray(x)


def read_knn(store, n_neighbors, key="neighbors", ok=None):
    """The cellNeighbors graph as umap-learn's ``(indices, distances)``, ``n_neighbors`` columns, self first.

    cellNeighbors stores obsp/<key>_distances as CSR with the cell itself (distance 0) plus k
    neighbours per row, so umap's ``n_neighbors`` (which counts the cell) is at most k + 1.
    ``ok`` (bool per cell) keeps only those cells: the cells without an embedding are empty rows of the graph, and
    the indices of the result refer to the kept cells, in order.
    """
    import anndata
    import zarr

    g = anndata.io.read_elem(zarr.open_group(str(store), mode="r")["obsp"][f"{key}_distances"]).tocsr()
    if ok is not None:
        g = g[ok][:, ok].tocsr()
    n = g.shape[0]
    counts = np.diff(g.indptr)
    have = int(counts.min())
    if n_neighbors > have:
        raise ValueError(f"precomputed_knn: n_neighbors={n_neighbors} but the stored graph has {have} "
                         f"entries per cell (self included): rerun cellNeighbors with -k >= {n_neighbors - 1}")
    idx = np.empty((n, n_neighbors), dtype=np.int32)
    dist = np.empty((n, n_neighbors), dtype=np.float32)
    for i in range(n):
        s, e = g.indptr[i], g.indptr[i + 1]
        cols, d = g.indices[s:e], g.data[s:e]
        # the self entry is an explicit 0 in the file; if a reader dropped it, put it back
        if i not in cols:
            cols, d = np.append(cols, i), np.append(d, 0.0)
        order = np.lexsort((cols != i, d))  # by distance, self first on ties
        idx[i] = cols[order][:n_neighbors]
        dist[i] = d[order][:n_neighbors]
    return idx, dist


def _fit_umap_learn(x, *, n_neighbors, min_dist, spread, metric, seed, threads, knn):
    import umap

    n_jobs = threads if seed is None else 1  # umap-learn forces 1 job whenever random_state is set
    kw = {}
    if knn is not None:
        kw["precomputed_knn"] = (knn[0], knn[1], None)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*n_jobs value 1 overridden.*")
        warnings.filterwarnings("ignore", message=".*precomputed_knn.*")
        reducer = umap.UMAP(
            n_components=2, n_neighbors=n_neighbors, min_dist=min_dist, spread=spread, metric=metric,
            random_state=seed, n_jobs=n_jobs, init="spectral", **kw)
        emb = reducer.fit_transform(x)
    return np.asarray(emb, dtype=np.float32), n_jobs, umap.__version__


def _fit_umapx(x, *, n_neighbors, min_dist, spread, metric, seed, threads, knn):
    from .._bin import find_binary

    exe = find_binary("umapx")
    # deterministic mode: same layout for the same seed whatever the thread count; seed=None: parallel mode
    mode = "parallel" if seed is None else "deterministic"
    with tempfile.TemporaryDirectory(prefix="umapx-") as tmp:
        tmp = Path(tmp)
        np.save(tmp / "idx.npy", knn[0])
        np.save(tmp / "dist.npy", knn[1])
        cmd = [exe, "--knn-idx", str(tmp / "idx.npy"), "--knn-dist", str(tmp / "dist.npy"),
               "--output", str(tmp / "out.npy"), "--min-dist", repr(float(min_dist)),
               "--spread", repr(float(spread)), "--seed", str(seed or 0), "--mode", mode,
               "--threads", str(max(1, int(threads)))]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode:
            raise RuntimeError(f"umapx failed ({proc.returncode}): {proc.stderr.strip()}")
        emb = np.load(tmp / "out.npy")
    version = subprocess.run([exe, "--version"], capture_output=True, text=True, check=False).stdout.strip()
    return np.asarray(emb, dtype=np.float32), int(threads), version


_ENGINES = {"umap-learn": _fit_umap_learn, "umapx": _fit_umapx}


def compute_umap(store, out_store=None, *, n_pcs=None, rep="X_pca", n_neighbors=15, min_dist=0.5, spread=1.0,
                 metric="euclidean", seed=0, threads=16, precomputed_knn=False, knn_key="neighbors",
                 engine="umapx", progress=None):
    """Compute obsm/X_umap (float32, n_cells x 2) and uns/umap from obsm/X_pca; return a summary dict.

    ``store`` is a cellRNA/cellNeighbors AnnData zarr store. With ``out_store`` the store is copied
    there first (an existing ``out_store`` is replaced) and the result is written into the copy;
    otherwise ``store`` is modified in place. Only obsm/X_umap and uns/umap are written.

    ``n_pcs``: first n_pcs columns of X_pca (None = all); the caller resolves ``auto``
    (e.g. uns/pca_n_pcs_*). cellRNA stores contain only cells that passed QC, so every X_pca row is
    used; NaN/inf is an error and the output has exactly as many rows as X_pca.

    ``seed`` and ``threads``: umap-learn is reproducible only with ``random_state`` set, and then it
    runs single-threaded (it overrides ``n_jobs`` to 1). So a fixed ``seed`` (default 0) gives the
    same layout every time but ``threads`` has no effect; ``seed=None`` runs ``n_jobs=threads``
    (parallel, not reproducible). ``params['threads']`` records the threads actually used.

    ``precomputed_knn``: use obsp/<knn_key>_distances (cellNeighbors) instead of umap-learn's own
    nearest-neighbour search. Needs n_neighbors <= k + 1 of the stored graph (the cell counts as one)
    and ``metric='euclidean'`` on the same columns that cellNeighbors used (all of X_pca by default:
    pass n_pcs=None or the same --n-dims). The neighbours are exact where umap-learn's are
    approximate (NN-descent), so the layout is similar but not identical; it skips the search time.

    ``progress``: optional callable ``progress(message: str)``.
    Returns ``{'engine', 'params', 'seconds', 'n_cells', 'path'}`` (``path`` = the store written).
    """
    if engine not in _ENGINES:
        raise ValueError(f"unknown engine {engine!r}; available: {', '.join(ENGINES)}")
    say = progress or (lambda msg: None)
    t0 = time.perf_counter()
    store = Path(store)
    x = _read_pca(store, n_pcs, rep)
    n_all = x.shape[0]
    # Rows without an embedding (ATAC cells failing QC carry NaN) are left out of the fit and written as NaN.
    ok = np.isfinite(x).all(axis=1)
    n = int(ok.sum())
    if n < 3 or n_neighbors < 2:
        raise ValueError("UMAP needs at least 3 cells and n_neighbors >= 2")
    n_neighbors = min(n_neighbors, n - 1)
    knn = None
    if precomputed_knn or engine == "umapx":
        precomputed_knn = True
        if metric != "euclidean":
            raise ValueError("precomputed_knn needs metric='euclidean' (cellNeighbors distances)")
        say("reading the cellNeighbors graph")
        knn = read_knn(store, n_neighbors, knn_key, None if ok.all() else ok)
    say(f"{engine} on {n} cells x {x.shape[1]} PCs")
    emb, n_jobs, version = _ENGINES[engine](
        x[ok] if n < n_all else x, n_neighbors=n_neighbors, min_dist=min_dist, spread=spread, metric=metric,
        seed=seed, threads=threads, knn=knn)
    if emb.shape != (n, 2) or emb.dtype != np.float32 or not np.isfinite(emb).all():
        raise RuntimeError(f"bad embedding: shape {emb.shape}, dtype {emb.dtype}")
    if n < n_all:
        full = np.full((n_all, 2), np.nan, dtype=np.float32)
        full[ok] = emb
        emb = full

    path = store
    if out_store is not None:
        path = Path(out_store)
        if path.resolve() != store.resolve():
            if path.exists():
                shutil.rmtree(path)
            say(f"copying {store} to {path}")
            shutil.copytree(store, path)
    params = dict(n_pcs=int(x.shape[1]), n_neighbors=int(n_neighbors), min_dist=float(min_dist),
                  spread=float(spread), metric=metric, seed=-1 if seed is None else int(seed),
                  threads=int(n_jobs), precomputed_knn=bool(precomputed_knn))
    _write(path, emb, dict(engine=engine, params=params, version=version))
    seconds = time.perf_counter() - t0
    say(f"done in {seconds:.1f}s")
    return dict(engine=engine, params=params, seconds=round(seconds, 3), n_cells=n, path=str(path))


def _write(path, emb, meta):
    import anndata
    import zarr

    was_consolidated = zarr.open_group(str(path), mode="r").metadata.consolidated_metadata is not None
    g = zarr.open_group(str(path), mode="r+", use_consolidated=False)
    for grp, name in (("obsm", "X_umap"), ("uns", "umap")):
        if grp in g and name in g[grp]:
            del g[grp][name]
    anndata.io.write_elem(g.require_group("obsm"), "X_umap", emb)
    anndata.io.write_elem(g.require_group("uns"), "umap", meta)
    if was_consolidated:  # anndata-written stores: keep the consolidated index in step
        zarr.consolidate_metadata(str(path))


def _seed(s):
    """--seed value: an integer (-1 = unseeded) or `random` (32 bits from OS entropy, printed)."""
    if s == "random":
        seed = secrets.randbits(32)
        print(f"seed = {seed} (random, from OS entropy)", file=sys.stderr, flush=True)
        return seed
    try:
        return int(s)
    except ValueError:
        raise argparse.ArgumentTypeError(f"`{s}` is not an integer or `random`") from None


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m cellTools.ui.umap", description=__doc__.split("\n")[0])
    ap.add_argument("store", help="AnnData zarr store with obsm/X_pca")
    ap.add_argument("--out", help="write a copy here instead of modifying STORE")
    ap.add_argument("--n-pcs", type=lambda s: s if s.startswith("auto-") else int(s), default=None,
                    help="first N PCs of X_pca, or auto-asymptote / auto-elbow / auto-jackstraw "
                         "(the count cellRNA --select-pcs stored); default all")
    ap.add_argument("--rep", default="X_pca", help="obsm embedding to lay out (X_pca for RNA, X_spectral for ATAC)")
    ap.add_argument("--n-neighbors", type=int, default=15)
    ap.add_argument("--min-dist", type=float, default=0.5)
    ap.add_argument("--spread", type=float, default=1.0)
    ap.add_argument("--metric", default="euclidean")
    ap.add_argument("--seed", type=_seed, default=os.environ.get("CELLTOOLS_SEED", "0"), help="-1 = no seed (parallel, not reproducible); random = a 32-bit seed from OS entropy, printed to stderr; default $CELLTOOLS_SEED or 0")
    ap.add_argument("-p", "--threads", type=int, default=16)
    ap.add_argument("--precomputed-knn", action="store_true", help="use the cellNeighbors graph")
    ap.add_argument("--knn-key", default="neighbors")
    ap.add_argument("--engine", default="umapx", choices=ENGINES)
    a = ap.parse_args(argv)
    try:
        res = compute_umap(
            a.store, a.out, n_pcs=a.n_pcs, rep=a.rep, n_neighbors=a.n_neighbors, min_dist=a.min_dist, spread=a.spread,
            metric=a.metric, seed=None if a.seed < 0 else a.seed, threads=a.threads,
            precomputed_knn=a.precomputed_knn, knn_key=a.knn_key, engine=a.engine,
            progress=lambda m: print(m, file=sys.stderr, flush=True))
    except (ValueError, RuntimeError) as e:
        print(f"cellStudio umap: {e}", file=sys.stderr)
        return 1
    print(json.dumps(res))
    return 0


if __name__ == "__main__":
    sys.exit(main())
