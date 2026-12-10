#!/usr/bin/env python
"""Benchmark of `cellCluster --resolution auto` against the default resolution 1.0.

Usage: python cluster_resolution_auto.py OUT.tsv NAME=STORE:GRAPH:LABELCOL ...
(LABELCOL may be empty for unlabelled stores; stores need a graph in obsp and are modified in place,
so pass copies). Per store: resolution 1.0 and auto (default tau 0.9; 0.8 and 0.95 once) at seeds 0, 10, 20,
-p 4. Reports chosen resolution, clusters, ARI/NMI vs labels (cellEval), mean pairwise ARI between the
three seeds (stability) and wall time of the cellCluster call.
"""
import itertools
import re
import subprocess
import sys
import time

import anndata as ad
import numpy as np
import zarr
from sklearn.metrics import adjusted_rand_score as ari

out, specs = sys.argv[1], sys.argv[2:]
rows = []
def run(store, graph, name, key, extra, seed):
    t = time.time()
    r = subprocess.run(["cellCluster", "-i", store, "--graph", graph, "--key-added", key, "--seed", str(seed), "-p", "4", *extra],
                       capture_output=True, text=True, check=True)
    return time.time() - t, r.stderr
def evalm(store, graph, key, ref):
    o = subprocess.run(["cellEval", "-i", store, "--labels", key, "--reference", ref, "--graph", graph, "--use-rep", "X_pca" if False else "X_pca",
                        "--metrics", "ari,nmi", "-p", "4"], capture_output=True, text=True, check=False)
    m = {ln.split("\t")[0]: ln.split("\t")[1] for ln in o.stdout.strip().splitlines()[1:]}
    return float(m.get("ari", "nan")), float(m.get("nmi", "nan"))
for spec in specs:
    name, rest = spec.split("=", 1)
    store, graph, ref = rest.split(":")
    settings = {"r1.0": ["--resolution", "1.0"], "auto": ["--resolution", "auto"],
                "auto_tau0.8": ["--resolution", "auto", "--auto-min-ari", "0.8"],
                "auto_tau0.95": ["--resolution", "auto", "--auto-min-ari", "0.95"]}
    for sname, extra in settings.items():
        seeds = [0, 10, 20] if sname in ("r1.0", "auto") else [0]
        keys, times, chosen = [], [], []
        for s in seeds:
            key = f"{sname}_s{s}"
            dt, err = run(store, graph, name, key, extra, s)
            keys.append(key); times.append(dt)
            m = re.search(r"chose ([0-9.]+)", err)
            chosen.append(float(m.group(1)) if m else 1.0)
            if s == 0 and sname == "auto":
                print(f"== {name} auto table\n{err}", file=sys.stderr)
        a = ad.read_zarr(zarr.open_group(store, mode="r", use_consolidated=False))
        labs = [a.obs[k] for k in keys]
        ncs = [lab.dropna().nunique() for lab in labs]
        stab = np.nan
        if len(keys) > 1:
            ps = []
            for x, y in itertools.combinations(labs, 2):
                ok = x.notna() & y.notna()
                ps.append(ari(x[ok], y[ok]))
            stab = float(np.mean(ps))
        ev = [evalm(store, graph, k, ref) if ref else (np.nan, np.nan) for k in keys]
        rows.append((name, sname, a.n_obs, ",".join(f"{c:g}" for c in chosen), np.mean(ncs),
                     np.mean([e[0] for e in ev]), np.mean([e[1] for e in ev]), stab, np.mean(times)))
        print(rows[-1], file=sys.stderr, flush=True)
with open(out, "w") as f:
    f.write("dataset\tsetting\tn_cells\tchosen_resolution_per_seed\tn_clusters\tARI\tNMI\tseed_stability_ARI\tseconds\n")
    for r in rows:
        f.write("\t".join(f"{v:.4f}" if isinstance(v, float) else str(v) for v in r) + "\n")
