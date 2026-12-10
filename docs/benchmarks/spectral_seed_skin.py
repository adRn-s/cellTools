#!/usr/bin/env python
"""Why does the k=15 kNN graph of cellSpectral-atac differ between seeds on SHARE-seq skin?  (see spectral_seed_skin.md)

    python docs/benchmarks/spectral_seed_skin.py WORKDIR [--bin-dir DIR] [--seeds 0 1 2 3 4] [--tag NAME] [--dataset shareseq_skin]
                                                  [--env KEY=VAL ...] [-p 16]

Per seed: run cellSpectral-atac on a copy of the store (the tool mutates it), read X_spectral and the eigenvalues, then
  - kNN-set overlap (k=15) with seed 0 using the first 5/10/20/all components, and without component 1 (c2..c30 as in the diag),
  - principal-angle cosines between seed-0 and seed-s subspaces of the first c components (mean, min),
  - kNN distance contrast d15/d1 (are neighbours nearly tied?),
  - Leiden (cellNeighbors -k 15 + cellCluster, resolution 1, one restart): ARI vs labels and ARI vs seed 0 clustering,
    for the full embedding and for components 2..30.
Output: TSV (dataset, tag, seed, metric, value) at spectral_seed_skin_<tag>.tsv next to this script.
"""
import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import zarr
from sklearn.metrics import adjusted_rand_score
from sklearn.neighbors import NearestNeighbors

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from spectral_n_features import datasets, prepare, read_store  # noqa: E402

ROOT = HERE.parents[1]
K = 15


def knn(emb):
    d, i = NearestNeighbors(n_neighbors=K + 1).fit(emb).kneighbors(emb)
    return i[:, 1:], d[:, 1:]


def overlap(a, b):
    return float(np.mean([len(set(x) & set(y)) / K for x, y in zip(a, b)]))


def angles(a, b):
    qa, _ = np.linalg.qr(a)
    qb, _ = np.linalg.qr(b)
    s = np.linalg.svd(qa.T @ qb, compute_uv=False)
    return float(s.mean()), float(s.min())


def leiden(emb, names, work, bins, seed, threads):
    st = work / f"leiden_{seed}.zarr"
    shutil.rmtree(st, ignore_errors=True)
    a = ad.AnnData(obs=pd.DataFrame(index=pd.Index(list(names), dtype=str)))
    a.obsm["X_emb"] = np.asarray(emb, dtype=np.float64)
    a.write_zarr(st)
    for cmd in ([bins / "cellNeighbors-rs", "-i", st, "--use-rep", "X_emb", "-k", K, "-p", threads],
                [bins / "cellCluster-rs", "-i", st, "--seed", seed, "--restarts", 1, "--min-cluster-size", 0,
                 "--resolution", 1, "-p", threads]):
        r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, check=False)
        if r.returncode:
            raise SystemExit(f"{cmd[0].name} failed: {r.stderr[-500:]}")
    obs = ad.read_zarr(zarr.open_group(str(st), mode="r", use_consolidated=False)).obs
    shutil.rmtree(st)
    return obs["leiden"].astype(str).to_numpy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work", type=Path)
    ap.add_argument("--data", type=Path, default=ROOT.parent / "scdeeptools" / "data")
    ap.add_argument("--bin-dir", type=Path, default=ROOT.parent / "scdeeptools" / "rust" / "target" / "release")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--dataset", default="shareseq_skin")
    ap.add_argument("--tag", default="default")
    ap.add_argument("--env", nargs="*", default=[])
    ap.add_argument("--no-leiden", action="store_true")
    ap.add_argument("-p", "--threads", type=int, default=16)
    a = ap.parse_args()
    env = dict(os.environ, **dict(e.split("=", 1) for e in a.env))
    src, needs_qc, labels, _ = datasets(a.data)[a.dataset]
    w = a.work
    shutil.rmtree(w, ignore_errors=True)
    w.mkdir(parents=True)
    base = w / "base.zarr"
    prepare(src, base, needs_qc)
    full = read_store(base)
    gate = full.obs["pass_qc"].to_numpy().astype(bool)
    names = np.asarray(full.obs_names)[gate]
    lab_ok = pd.Index(names).isin(labels.index)
    y, _ = pd.factorize(labels.reindex(names[lab_ok]).to_numpy())
    rows = []
    add = lambda s, m, v: rows.append((a.dataset, a.tag, s, m, v))  # noqa: E731
    embs, nn, lab = {}, {}, {}
    for s in a.seeds:
        st = w / f"s{s}.zarr"
        shutil.copytree(base, st)
        r = subprocess.run([str(a.bin_dir / "cellSpectral-atac-rs"), "-i", str(st), "--seed", str(s), "-p", str(a.threads)],
                           capture_output=True, text=True, env=env, check=False)
        if r.returncode:
            raise SystemExit(r.stderr[-500:])
        embs[s] = np.asarray(read_store(st).obsm["X_spectral"])[gate]
        ev = pd.read_csv(w / f"s{s}.spectral.tsv", sep="\t")
        for c, e in zip(ev["component"], ev["eigenvalue"]):
            add(s, f"eigenvalue_c{c}", float(e))
        shutil.rmtree(st)
        print(f"seed {s} done: {r.stderr.strip()}", flush=True)
    s0 = a.seeds[0]
    variants = [("c5", slice(0, 5)), ("c10", slice(0, 10)), ("c20", slice(0, 20)), ("c30", slice(0, 30)), ("all", slice(None)),
                ("c2_30", slice(1, 30)), ("c2_10", slice(1, 10))]
    for name, sl in variants:
        for s in a.seeds:
            nn[(name, s)], d = knn(embs[s][:, sl])
            if name == "all":
                add(s, "d15_over_d1_median", float(np.median(d[:, -1] / np.maximum(d[:, 0], 1e-300))))
        for s in a.seeds[1:]:
            add(s, f"knn_overlap_vs_seed0_{name}", overlap(nn[(name, s0)], nn[(name, s)]))
            m, mn = angles(embs[s0][:, sl], embs[s][:, sl])
            add(s, f"subspace_cos_mean_{name}", m)
            add(s, f"subspace_cos_min_{name}", mn)
    if not a.no_leiden:
        for name, sl in (("all", slice(None)), ("c2_30", slice(1, 30))):
            for s in a.seeds:
                lab[(name, s)] = leiden(embs[s][:, sl], names, w, a.bin_dir, s, a.threads)
                add(s, f"leiden_ari_vs_labels_{name}", adjusted_rand_score(y, lab[(name, s)][lab_ok]))
                add(s, f"leiden_clusters_{name}", len(set(lab[(name, s)])))
            for s in a.seeds[1:]:  # same data, different embedding seed (Leiden seed = embedding seed)
                add(s, f"leiden_ari_vs_seed0_{name}", adjusted_rand_score(lab[(name, s0)], lab[(name, s)]))
    out = HERE / f"spectral_seed_skin_{a.tag}.tsv"
    pd.DataFrame(rows, columns=["dataset", "tag", "seed", "metric", "value"]).to_csv(out, sep="\t", index=False)
    shutil.rmtree(w, ignore_errors=True)
    print("wrote", out)


if __name__ == "__main__":
    main()
