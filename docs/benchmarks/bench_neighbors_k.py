"""Benchmark `-k 15` against `-k auto` (and a k sweep) for cellNeighbors and cellWNN on labelled stores.

Each input store holds one embedding in `obsm` and the reference labels in `obs/label` (made by
the prep steps described in docs/benchmarks/neighbors_k_auto.md). Per (dataset, k) the script
runs cellNeighbors or cellWNN, then cellCluster (Leiden) at three seeds, and reports

  * k_chosen, wall seconds of the graph tool (stderr says the k that `auto` chose),
  * kNN label purity: fraction of non-self neighbours with the cell's label (cell-weighted and
    macro-averaged over labels),
  * ARI / NMI of Leiden (resolution 1, mean of 3 seeds) against the labels, number of clusters,
  * best ARI over resolutions 0.5 / 1 / 2 (seed 0), to separate "k changes the resolution" from
    "k gives a better graph",
  * seed stability: mean pairwise ARI between the Leiden labellings of the 3 seeds.

Usage: bench_neighbors_k.py WORKDIR OUT.tsv [dataset ...]   (binaries from $CELLTOOLS_BIN_DIR or PATH)
"""
import itertools
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import zarr
from sklearn.metrics import adjusted_rand_score as ari
from sklearn.metrics import normalized_mutual_info_score as nmi

KS = ["5", "10", "15", "30", "50", "100", "auto"]
SEEDS = [0, 1, 2]
THREADS = "4"
# name -> (stores, rep arguments); two stores = cellWNN
DATASETS = {
    "bmmc_rna": (["bmmc_rna"], "X_pca"),
    "bmmc_atac": (["bmmc_atac"], "X_spectral"),
    "bmmc_wnn": (["bmmc_rna", "bmmc_atac"], None),
    "b10k_rna": (["b10k_rna"], "X_pca"),
    "b10k_atac": (["b10k_atac"], "X_spectral"),
    "b10k_wnn": (["b10k_rna", "b10k_atac"], None),
    "ssbrain_atac": (["ssbrain_atac"], "X_spectral"),
    "ssskin_atac": (["ssskin_atac"], "X_spectral"),
}


def binary(name):
    d = os.environ.get("CELLTOOLS_BIN_DIR")
    if d and (Path(d) / name).is_file():
        return str(Path(d) / name)
    return shutil.which(name) or sys.exit(f"{name} not found")


def read(path):
    return ad.read_zarr(zarr.open_group(str(path), mode="r", use_consolidated=False))


def run(cmd):
    t = time.time()
    r = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return time.time() - t, r.stderr


def purity(store, key, labels):
    """Mean fraction of non-self stored neighbours sharing the cell's label (cell and macro)."""
    m = read(store).obsp[key].tocsr()
    lab = np.unique(labels, return_inverse=True)[1]
    rows = np.repeat(np.arange(m.shape[0]), np.diff(m.indptr))
    keep = rows != m.indices
    same = (lab[rows] == lab[m.indices]) & keep
    num = np.bincount(rows, weights=same, minlength=m.shape[0])
    den = np.bincount(rows, weights=keep, minlength=m.shape[0])
    p = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
    macro = np.mean([p[lab == c].mean() for c in np.unique(lab)])
    return p.mean(), macro


def cluster(store, graph, res, seed):
    key = f"l_{res}_{seed}"
    run([binary("cellCluster-rs"), "-i", str(store), "--graph", graph, "--key-added", key,
         "--resolution", str(res), "--seed", str(seed), "--restarts", "1", "-p", THREADS])
    return key


def bench(name, work, writer):
    stores, rep = DATASETS[name]
    base = work / "stores"
    labels = read(base / f"{stores[0]}.zarr").obs["label"].astype(str).values
    for k in KS:
        run_dir = work / "runs" / f"{name}_k{k}.zarr"
        shutil.rmtree(run_dir, ignore_errors=True)
        run_dir.parent.mkdir(parents=True, exist_ok=True)
        if len(stores) == 1:
            shutil.copytree(base / f"{stores[0]}.zarr", run_dir)
            secs, err = run([binary("cellNeighbors-rs"), "-i", str(run_dir), "--use-rep", rep, "-k", k, "-p", THREADS])
            graph, dist = "neighbors_connectivities", "neighbors_distances"
            labs = labels
        else:
            secs, err = run([binary("cellWNN-rs"), "--input1", str(base / f"{stores[0]}.zarr"),
                             "--input2", str(base / f"{stores[1]}.zarr"), "-o", str(run_dir), "-k", k, "-p", THREADS])
            graph, dist = "wnn_connectivities", "wnn_distances"
            names = read(run_dir).obs_names
            full = read(base / f"{stores[0]}.zarr").obs["label"].astype(str)
            labs = full.reindex(names).values
        k_used = int(re.findall(r"\bk=(\d+)", err)[-1])
        pu, pm = purity(run_dir, dist, labs)
        res_labels = {}
        best = 0.0
        for res in (0.5, 1.0, 2.0):
            key = cluster(run_dir, graph, res, 0)
            lab = read(run_dir).obs[key].astype(str).values
            best = max(best, ari(labs, lab))
            if res == 1.0:
                res_labels[0] = lab
        for s in SEEDS[1:]:
            key = cluster(run_dir, graph, 1.0, s)
            res_labels[s] = read(run_dir).obs[key].astype(str).values
        a = [ari(labs, res_labels[s]) for s in SEEDS]
        n = [nmi(labs, res_labels[s]) for s in SEEDS]
        stab = np.mean([ari(res_labels[i], res_labels[j]) for i, j in itertools.combinations(SEEDS, 2)])
        ncl = np.mean([len(set(res_labels[s])) for s in SEEDS])
        row = [name, k, str(k_used), f"{secs:.1f}", f"{pu:.4f}", f"{pm:.4f}", f"{np.mean(a):.4f}",
               f"{np.mean(n):.4f}", f"{ncl:.1f}", f"{best:.4f}", f"{stab:.4f}"]
        writer.write("\t".join(row) + "\n")
        writer.flush()
        print(*row, flush=True)
        shutil.rmtree(run_dir, ignore_errors=True)


def main():
    work, out = Path(sys.argv[1]), Path(sys.argv[2])
    names = sys.argv[3:] or list(DATASETS)
    new = not out.exists()
    with out.open("a") as w:
        if new:
            w.write("dataset\tk_arg\tk_used\tgraph_s\tpurity\tpurity_macro\tari\tnmi\tn_clusters\tari_best_res\tseed_ari\n")
        for n in names:
            bench(n, work, w)


if __name__ == "__main__":
    main()
