"""Worker: umap-learn 2-D layout from a precomputed kNN graph, timed in its own process (umap-rs evaluation).

Input is an .npz with X (n x d float32), knn_idx (n x k int32, self first), knn_dist (n x k float32): the same
arrays umap-rs gets. NUMBA_NUM_THREADS must be set by the caller (before numba is imported, hence env, not flag).
Seeded (`--seed N`) umap-learn runs single-threaded and deterministic; `--seed -1` (random_state=None) runs the
SGD in parallel, like umap-rs. One JSON line on stdout: import / JIT warm-up / fit times.
"""
import argparse
import json
import os
import time

import numpy as np
import psutil

t_proc = time.perf_counter()
ap = argparse.ArgumentParser()
ap.add_argument("npz")
ap.add_argument("-o", "--output", required=True)
ap.add_argument("--min-dist", type=float, default=0.1)
ap.add_argument("--spread", type=float, default=1.0)
ap.add_argument("--epochs", type=int, default=None)
ap.add_argument("--init", default="spectral", help="spectral | random | npy:<file>")
ap.add_argument("--seed", type=int, default=-1, help="-1: random_state=None (parallel SGD)")
ap.add_argument("--no-warmup", action="store_true")
ap.add_argument("--save-init", help="also write the initial layout umap-learn would start SGD from (n_epochs=0 fit)")
a = ap.parse_args()

t = time.perf_counter()
import umap  # noqa: E402

import_s = time.perf_counter() - t
z = np.load(a.npz)
X, idx, dist = z["X"], z["knn_idx"], z["knn_dist"]
n, k = idx.shape
rs = None if a.seed < 0 else a.seed
init = a.init
if init.startswith("npy:"):
    init = np.load(init[4:]).astype(np.float32)


def make(n_epochs, init_, rs_, idx_, dist_, **kw):
    return umap.UMAP(n_neighbors=idx_.shape[1], min_dist=a.min_dist, spread=a.spread, n_components=2, n_epochs=n_epochs,
                     init=init_, random_state=rs_, precomputed_knn=(idx_, dist_, None), low_memory=False, verbose=False, **kw)


jit_s = 0.0
if not a.no_warmup:  # compile the numba kernels on a toy problem so fit_s is the warm cost
    t = time.perf_counter()
    rng = np.random.default_rng(0)
    Xw = rng.normal(size=(400, X.shape[1])).astype(np.float32)
    d2 = ((Xw[:, None, :] - Xw[None, :, :]) ** 2).sum(-1)
    iw = np.argsort(d2, axis=1)[:, :k].astype(np.int32)
    dw = np.sqrt(np.take_along_axis(d2, iw, 1)).astype(np.float32)
    for e in (None, 0):
        make(e if e is not None else 20, "spectral" if a.init == "spectral" else "random", rs, iw, dw).fit(Xw)
    jit_s = time.perf_counter() - t

rss0 = psutil.Process().memory_info().rss
out = {"tool": "umap-learn", "version": umap.__version__, "n": n, "k": k, "threads": int(os.environ.get("NUMBA_NUM_THREADS", 0)),
       "seed": a.seed, "init": a.init if not a.init.startswith("npy:") else "npy", "min_dist": a.min_dist, "import_s": import_s, "jit_s": jit_s, "rss_before_fit_mb": rss0 / 2**20}
if a.save_init:
    t = time.perf_counter()
    m0 = make(0, "spectral", rs, idx, dist).fit(X)
    out["init_s"] = time.perf_counter() - t  # graph + spectral init, no SGD
    np.save(a.save_init, m0.embedding_.astype(np.float32))
t = time.perf_counter()
m = make(a.epochs, init, rs, idx, dist).fit(X)
out["fit_s"] = time.perf_counter() - t
out["a"], out["b"] = float(m._a), float(m._b)
out["epochs"] = int(m.n_epochs) if m.n_epochs else (500 if n <= 10000 else 200)
g = m.graph_
out["n_graph_edges"], out["graph_weight_sum"] = int(g.nnz), float(g.data.sum())
np.save(a.output, m.embedding_.astype(np.float32))
out["total_in_process_s"] = time.perf_counter() - t_proc
print(json.dumps(out))
