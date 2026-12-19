"""cellStability: run one stage at N seeds derived from a master seed and report agreement.

Seeds: seed_i = mix(master, i) (SplitMix64, SEED CONTRACT b); index 0 is not the master seed.
Stages:

* ``cluster``: cellCluster on an obsp graph, one run per seed on one working copy of ``-i``, each
  with its own key ``obs/stability_cluster_<i>``. Reports the number of clusters per run and the
  pairwise ARI of the label sets (mean and min). ``-i`` and its decisions sidecar are not touched.
* ``spectral``: cellSpectral-atac, one run per seed on a copy of the store (the tool has no
  key option). Reports, per run, the mean kNN-set overlap (k=15) with the other runs, and the
  pairwise overlap (mean and min). Nothing is written to ``-i``.

Binaries are found like the other Python wrappers (``CELLTOOLS_BIN_DIR``, ``PATH``, source tree).

    cellStability -i STORE --stage cluster --seed 0 --seeds 5 [--graph neighbors_connectivities] [--workdir DIR]
    cellStability -i STORE --stage spectral --seeds 5 [--workdir DIR] [--tsv PATH]
"""

from __future__ import annotations

import argparse
import os
import secrets
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from itertools import combinations
from pathlib import Path

import numpy as np

from cellTools._bin import find_binary

STAGES = ("cluster", "spectral")
K = 15
MASK64 = (1 << 64) - 1
_GOLDEN = 0x9E3779B97F4A7C15


def mix(seed, i):
    """SplitMix64 sub-seed ``i`` of ``seed`` (the Rust ``mix`` in SEED CONTRACT b)."""
    z = (seed + (i + 1) * _GOLDEN) & MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return z ^ (z >> 31)


def derive_seeds(master, n):
    return [mix(master, i) for i in range(n)]


def ari_pairs(labelings):
    """Adjusted Rand index of every pair of label arrays (``itertools.combinations`` order)."""
    from sklearn.metrics import adjusted_rand_score

    return [adjusted_rand_score(a, b) for a, b in combinations(labelings, 2)]


def knn_sets(emb, k=K):
    """Indices of the k nearest neighbours of each row, self excluded (self is column 0)."""
    from sklearn.neighbors import NearestNeighbors

    return NearestNeighbors(n_neighbors=k + 1).fit(emb).kneighbors(emb, return_distance=False)[:, 1:]


def overlap(a, b, k=K):
    """Mean over cells of |kNN_a and kNN_b| / k, rows aligned."""
    return float(np.mean([len(set(x) & set(y)) / k for x, y in zip(a, b)]))


def _env_int(name, default):
    raw = os.environ.get(name)
    if not raw:
        return default
    try:
        return int(raw)
    except ValueError:
        sys.exit(f"Error: {name}={raw!r} is not an integer")


def _seed(s):
    """--seed value: an integer, or `random` (64 bits from OS entropy, printed so the run can be replayed)."""
    if s == "random":
        seed = secrets.randbits(64)
        print(f"cellStability: master seed = {seed} (random, from OS entropy)", file=sys.stderr, flush=True)
        return seed
    try:
        return int(s)
    except ValueError:
        raise argparse.ArgumentTypeError(f"`{s}` is not an integer or `random`") from None


def parse_args(argv=None):
    ap = argparse.ArgumentParser(
        prog="cellStability",
        description="Run one stage at N derived seeds and report agreement (ARI or kNN overlap).",
    )
    ap.add_argument("-i", "--input", required=True, type=Path,
                    help="AnnData Zarr store (never modified: every run uses a copy)")
    ap.add_argument("--stage", required=True, choices=STAGES)
    ap.add_argument("--seed", type=_seed, default=os.environ.get("CELLTOOLS_SEED") or "0",
                    help="master seed, or `random` for one from OS entropy, printed (default $CELLTOOLS_SEED, else 0)")
    ap.add_argument("--seeds", type=int, default=_env_int("CELLTOOLS_SEED_SWEEPS", 5),
                    help="number of derived seeds, >= 2 (default $CELLTOOLS_SEED_SWEEPS, else 5)")
    ap.add_argument("--graph", default="neighbors_connectivities",
                    help="cluster: obsp graph to cluster (default neighbors_connectivities)")
    ap.add_argument("-p", "--threads", type=int, default=16)
    ap.add_argument("--workdir", type=Path,
                    help="directory for the store copies (default: temporary, removed); keep it to inspect "
                         "the per-seed keys")
    ap.add_argument("--tsv", type=Path, help="also write the table to this file")
    a = ap.parse_args(argv)
    if not 0 <= a.seed <= MASK64:
        ap.error("--seed must fit in 64 bits")
    if a.seeds < 2:
        ap.error("--seeds must be >= 2")
    return a


def _run(name, args):
    r = subprocess.run([find_binary(name), *map(str, args)], capture_output=True, text=True, check=False)
    if r.returncode:
        sys.exit(f"Error: {name} failed: {r.stderr[-500:]}")


def _cluster_stage(store, seeds, graph, threads, workdir):
    """Per-run cluster counts and the pairwise ARI list, on one working copy of the store."""
    import zarr
    from anndata.io import read_elem

    work = workdir / "cluster.zarr"
    if work.exists():
        shutil.rmtree(work)
    shutil.copytree(store, work)
    labels, counts = [], []
    for i, s in enumerate(seeds):
        key = f"stability_cluster_{i}"
        _run("cellCluster-rs", ["-i", work, "--graph", graph, "--key-added", key, "--seed", s, "-p", threads])
        lab = read_elem(zarr.open_group(str(work), mode="r")["obs"])[key].to_numpy()
        labels.append(lab)
        counts.append(len(np.unique(lab)))
    return counts, ari_pairs(labels)


def _spectral_stage(store, seeds, threads, workdir):
    """Per-run mean kNN overlap with the other runs, and the pairwise overlap list."""
    import zarr

    embs = []
    for i, s in enumerate(seeds):
        run_store = workdir / f"spectral_{i}.zarr"
        shutil.copytree(store, run_store)
        _run("cellSpectral-atac-rs", ["-i", run_store, "--seed", s, "-p", threads])
        embs.append(np.asarray(zarr.open_group(str(run_store), mode="r")["obsm"]["X_spectral"][...],
                               dtype=np.float64))
        shutil.rmtree(run_store)
    ok = np.logical_and.reduce([np.isfinite(e).all(1) for e in embs])
    knn = [knn_sets(e[ok]) for e in embs]
    n = len(seeds)
    pair = {(i, j): overlap(knn[i], knn[j]) for i, j in combinations(range(n), 2)}
    per_run = [float(np.mean([pair[min(i, j), max(i, j)] for j in range(n) if j != i])) for i in range(n)]
    return per_run, list(pair.values())


@contextmanager
def _workdir(path):
    if path is not None:
        path.mkdir(parents=True, exist_ok=True)
        yield path
        return
    with tempfile.TemporaryDirectory(prefix="cellstability_") as tmp:
        yield Path(tmp)


def main(argv=None):
    a = parse_args(argv)
    seeds = derive_seeds(a.seed, a.seeds)
    print(f"cellStability: stage={a.stage} master seed={a.seed} runs={a.seeds} seeds={seeds}",
          file=sys.stderr)

    if a.stage == "cluster":
        header, label, fmt = "n_clusters", "ARI", str
        with _workdir(a.workdir) as wd:
            per_run, pairs = _cluster_stage(a.input, seeds, a.graph, a.threads, wd)
    else:
        header, label, fmt = f"knn_overlap_k{K}", f"spectral kNN overlap k={K}", lambda v: f"{v:.4f}"
        with _workdir(a.workdir) as wd:
            per_run, pairs = _spectral_stage(a.input, seeds, a.threads, wd)

    summary = f"{label} over {len(pairs)} pairs: mean {np.mean(pairs):.4f} min {np.min(pairs):.4f}"
    rows = [(i, s, fmt(v)) for i, (s, v) in enumerate(zip(seeds, per_run))]
    lines = [f"{'run':>4}  {'seed':>20}  {header:>14}"]
    lines += [f"{i:>4}  {s:>20}  {v:>14}" for i, s, v in rows]
    lines.append(summary)
    print("\n".join(lines))
    if a.tsv:
        with open(a.tsv, "w") as fh:
            fh.write(f"run\tseed\t{header}\n")
            fh.writelines(f"{i}\t{s}\t{v}\n" for i, s, v in rows)
            fh.write(f"# {summary}\n")
