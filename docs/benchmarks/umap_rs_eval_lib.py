"""Helpers for the umap-rs vs umap-learn notebooks (docs/benchmarks/umap_rs_eval_*.ipynb)."""
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import numba
import numpy as np
import pandas as pd
import zarr
from scipy.spatial import procrustes
from scipy.stats import spearmanr
from sklearn.metrics import silhouette_score
from sklearn.neighbors import NearestNeighbors

HERE = Path(__file__).resolve().parent
TMP = Path(os.environ.get("TMPDIR", "/tmp"))
WORK = TMP / "umaprs"
STORES = WORK / "stores"
OUT = WORK / "out"
OUT.mkdir(parents=True, exist_ok=True)
RS_BINS = {  # umap-rs 0.4.5 as published ("asis") and with the two patches in docs/benchmarks/*.patch
    "asis": TMP / "cargo-target-umaprs" / "release" / "umaprs-layout",
    "alias": TMP / "cargo-target-umaprs-p1" / "release" / "umaprs-layout",  # umap_rs_alias_tail.patch
    "kernel": TMP / "cargo-target-umaprs-p2" / "release" / "umaprs-layout",  # umap_rs_kernel.patch
    "fixed": TMP / "cargo-target-umaprs-p12" / "release" / "umaprs-layout",  # both
    "pr6": TMP / "cargo-target-umaprs-pr6" / "release" / "umaprs-layout",  # upstream PR #6 (head 8093e80)
    "pr6seed": TMP / "cargo-target-umaprs-pr6seed" / "release" / "umaprs-layout",  # PR #6 + keanemind 0cad4b7, built with --features sgd-seed
}
LEARN = HERE / "umaplearn_layout.py"
PY = sys.executable


# ------------------------------------------------------------------ data
def load(name):
    """Read a prepared store in place (never written): X_pca, exact kNN graphs, leiden, labels (None if the set has none)."""
    g = zarr.open_group(str(STORES / f"{name}.zarr"), mode="r", use_consolidated=False)
    X = np.asarray(g["obsm/X_pca"][:], dtype=np.float32)
    bc = np.array([str(x) for x in g[f"obs/{g['obs'].attrs['_index']}"][:]])
    lg = g["obs/leiden"]
    raw = lg["codes"][:] if "codes" in lg else lg[:]  # categorical (codes) or string array
    leiden = pd.factorize(np.array([str(x) for x in raw]), sort=True)[0]
    d = dict(name=name, store=str(STORES / f"{name}.zarr"), X=X, barcodes=bc, leiden=leiden.astype(int), labels=None)
    lab = STORES / f"{name}.labels.tsv"
    if lab.exists():
        m = pd.read_csv(lab, sep="\t").drop_duplicates("barcode").set_index("barcode")["label"]
        d["labels"] = np.array([m.get(b, "NA") for b in bc])
    for key in ("ct15", "ct49"):
        gg = g[f"obsp/{key}_distances"]
        ip, ix, dt = gg["indptr"][:], gg["indices"][:], gg["data"][:]
        w = int(ip[1] - ip[0])
        d[key] = (ix.reshape(-1, w).astype(np.int32), dt.reshape(-1, w).astype(np.float32))
        assert (d[key][0][:, 0] == np.arange(len(bc))).all() and (d[key][1][:, 0] == 0).all(), "self-first order violated"
        assert (np.diff(d[key][1], axis=1) >= -1e-6).all(), "neighbours not ascending"
    return d


def knn(d, k):
    """First k columns (self + k-1 nearest) of the exact graph: ct15 holds 16 columns, ct49 holds 50."""
    key = "ct15" if k <= d["ct15"][0].shape[1] else "ct49"
    i, s = d[key]
    return np.ascontiguousarray(i[:, :k]), np.ascontiguousarray(s[:, :k])


# ------------------------------------------------------------------ running tools (separate process: wall time + peak RSS)
def _run(cmd, env=None):
    e = dict(os.environ, **(env or {}))
    t = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=e)
    out, err = p.communicate()
    wall = time.perf_counter() - t
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)  # children are reaped one at a time: track the delta via a fresh wait4 below
    return p.returncode, out, err, wall


def run_proc(cmd, env=None):
    """Run cmd, return (stdout json, wall_s, peak_rss_mb of that child only) using wait4's rusage."""
    e = dict(os.environ, **(env or {}))
    t = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=e)
    # communicate() would reap without exposing rusage; read the pipes first, then wait4
    import threading
    bufs = {}

    def rd(name, f):
        bufs[name] = f.read()

    th = [threading.Thread(target=rd, args=(n, f)) for n, f in (("o", p.stdout), ("e", p.stderr))]
    [x.start() for x in th]
    _, status, ru = os.wait4(p.pid, 0)
    [x.join() for x in th]
    wall = time.perf_counter() - t
    p.returncode = os.waitstatus_to_exitcode(status)
    if p.returncode != 0:
        raise RuntimeError(f"{cmd[0]} failed ({p.returncode}): {bufs['e'][-2000:]}")
    return json.loads(bufs["o"].strip().splitlines()[-1]), wall, ru.ru_maxrss / 1024


def run_rs(d, k, min_dist=0.1, init="random", seed=0, threads=16, tag=None, a=None, b=None, epochs=None, spread=1.0, variant="asis", chunk=0):
    """umap-rs on the first k columns of the store's exact graph. init: random | pca | npy:<file>."""
    tag = tag or f"rs-{variant}-c{chunk}_{d['name']}_{init.split(':')[0]}_k{k}_md{min_dist}_s{seed}_p{threads}"
    out = OUT / f"{tag}.npy"
    key = "ct15" if k <= d["ct15"][0].shape[1] else "ct49"
    cmd = [str(RS_BINS[variant]), "-i", d["store"], "--knn-key", key, "-k", str(k), "--min-dist", str(min_dist), "--spread", str(spread),
           "--init", init, "--seed", str(seed), "-p", str(threads), "--chunk", str(chunk), "-o", str(out)]
    if a is not None:
        cmd += ["--a", str(a), "--b", str(b)]
    if epochs:
        cmd += ["--epochs", str(epochs)]
    j, wall, rss = run_proc(cmd)
    j.update(wall_s=wall, peak_rss_mb=rss)
    return np.load(out), j


def run_learn(d, k, min_dist=0.1, init="spectral", seed=-1, threads=16, tag=None, save_init=None, warmup=True, epochs=None, spread=1.0):
    """umap-learn in a fresh process (numba threads = threads), same exact kNN arrays. seed -1 = parallel/unseeded."""
    tag = tag or f"ul_{d['name']}_{init.split(':')[0]}_k{k}_md{min_dist}_s{seed}_p{threads}"
    i, s = knn(d, k)
    npz = OUT / f"{d['name']}_k{k}.npz"
    if not npz.exists():
        np.savez(npz, X=d["X"], knn_idx=i, knn_dist=s)
    out = OUT / f"{tag}.npy"
    cmd = [PY, "-I", str(LEARN), str(npz), "-o", str(out), "--min-dist", str(min_dist), "--spread", str(spread), "--init", init, "--seed", str(seed)]
    if save_init:
        cmd += ["--save-init", str(save_init)]
    if not warmup:
        cmd += ["--no-warmup"]
    if epochs:
        cmd += ["--epochs", str(epochs)]
    env = dict(NUMBA_NUM_THREADS=str(threads), OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads), NUMBA_CACHE_DIR=str(WORK / "numba-cache"))
    j, wall, rss = run_proc(cmd, env)
    j.update(wall_s=wall, peak_rss_mb=rss)
    return np.load(out), j


# ------------------------------------------------------------------ metrics
def lowd_knn(Y, k=15):
    nn = NearestNeighbors(n_neighbors=k + 1).fit(Y)
    return nn.kneighbors(Y, return_distance=False)[:, 1:]


def knn_preservation(d, Y, k=15):
    """Mean fraction of each cell's k exact high-D neighbours (PCA space, non-self) that are also its k nearest in 2-D."""
    hi = d["ct15"][0][:, 1 : k + 1]
    lo = lowd_knn(Y, k)
    return float(np.mean([len(set(a) & set(b)) / k for a, b in zip(hi, lo)]))


@numba.njit(parallel=True, cache=True)
def _trust_penalty(X, lo, hi, k):
    """sum over cells and 2-D neighbours j of max(rank_hi(i, j) - k, 0). rank_hi is read off the exact high-D
    neighbour list when j is in it (column c <-> rank c, self is column 0) and counted over all cells otherwise."""
    n = X.shape[0]
    pen = np.zeros(n)
    for i in numba.prange(n):
        D = None
        for t in range(lo.shape[1]):
            j = lo[i, t]
            rank = -1
            for c in range(1, hi.shape[1]):
                if hi[i, c] == j:
                    rank = c
                    break
            if rank < 0:
                if D is None:
                    D = np.empty(n)
                    for m in range(n):
                        s = 0.0
                        for f in range(X.shape[1]):
                            dd = X[i, f] - X[m, f]
                            s += dd * dd
                        D[m] = s
                    D[i] = -1.0
                cnt = 0
                for m in range(n):
                    if D[m] < D[j]:
                        cnt += 1
                rank = cnt
            if rank > k:
                pen[i] += rank - k
    return pen.sum()


def trustworthiness(d, Y, k=15):
    """Venna & Kaski trustworthiness T(k) of the 2-D layout Y w.r.t. the 50-D PCA space (exact; ranks counted over all cells).
    Checked against sklearn.manifold.trustworthiness to 7 digits on pbmc3k."""
    n = len(Y)
    pen = _trust_penalty(d["X"].astype(np.float64), lowd_knn(Y, k).astype(np.int64), d["ct49"][0].astype(np.int64), k)
    return float(1 - 2.0 / (n * k * (2 * n - 3 * k - 1)) * pen)


def silhouette(Y, labels, sample=8000, seed=0):
    ok = labels != "NA" if labels.dtype.kind in "OU" else np.ones(len(labels), bool)
    idx = np.flatnonzero(ok)
    if len(idx) > sample:
        idx = np.sort(np.random.default_rng(seed).choice(idx, sample, replace=False))
    return float(silhouette_score(Y[idx], labels[idx]))


def label_purity(Y, labels, k=15):
    nb = lowd_knn(Y, k)
    return float((labels[nb] == labels[:, None]).mean())


def procrustes_disparity(A, B):
    """scipy Procrustes after translation, uniform scale and rotation/reflection: 0 = same shape, 1 = unrelated."""
    return float(procrustes(A, B)[2])


def knn_overlap(A, B, k=15):
    a, b = lowd_knn(A, k), lowd_knn(B, k)
    return float(np.mean([len(set(x) & set(y)) / k for x, y in zip(a, b)]))


def centroid_corr(A, B, clusters):
    """Spearman correlation of the between-cluster centroid distances in two layouts (global arrangement, transform free)."""
    ids = [c for c in np.unique(clusters) if (clusters == c).sum() >= 20]
    ca = np.array([np.median(A[clusters == c], 0) for c in ids])
    cb = np.array([np.median(B[clusters == c], 0) for c in ids])
    iu = np.triu_indices(len(ids), 1)
    da = np.linalg.norm(ca[:, None] - ca[None], axis=-1)[iu]
    db = np.linalg.norm(cb[:, None] - cb[None], axis=-1)[iu]
    return float(spearmanr(da, db)[0])


def quality(d, Y, k=15):
    r = dict(knn_pres=knn_preservation(d, Y, k), trust=trustworthiness(d, Y, k))
    if d["labels"] is not None:
        r["sil_label"] = silhouette(Y, d["labels"])
        r["purity_label"] = label_purity(Y, d["labels"], k)
    r["sil_leiden"] = silhouette(Y, d["leiden"].astype(str))
    return r


def high_d_reference(d):
    """Silhouette of the labels / clusters in the 50-D PCA space itself (what a perfect 2-D layout could at most mirror)."""
    r = {}
    if d["labels"] is not None:
        r["sil_label"] = silhouette(d["X"], d["labels"])
    r["sil_leiden"] = silhouette(d["X"], d["leiden"].astype(str))
    return r


def agreement(A, B, clusters):
    return dict(procrustes=procrustes_disparity(A, B), knn_overlap=knn_overlap(A, B), centroid_rho=centroid_corr(A, B, clusters))


# ------------------------------------------------------------------ plotting
def scatter(ax, Y, c, title="", s=1.0, legend=False):
    """Scatter of a 2-D layout coloured by a categorical vector (tab20 up to 20 classes, gist_ncar beyond)."""
    import matplotlib.pyplot as plt

    cats = pd.Categorical(c)
    m = len(cats.categories)
    col = plt.get_cmap("tab20")((np.arange(m) % 20) / 19) if m <= 20 else plt.get_cmap("gist_ncar")(np.linspace(0.02, 0.98, m))
    ax.scatter(Y[:, 0], Y[:, 1], c=col[cats.codes], s=s, linewidths=0, rasterized=True)
    ax.set_title(title, fontsize=8)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_aspect("equal", adjustable="datalim")
    if legend:
        for i, cat in enumerate(cats.categories):
            ax.scatter([], [], color=col[i], s=18, label=str(cat))
        ax.legend(fontsize=6, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False)


def pmap(fn, items, workers=8):
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(workers) as ex:
        return list(ex.map(fn, items))
