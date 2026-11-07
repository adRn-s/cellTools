#!/usr/bin/env python
"""Stage-wise parity of cellTools vs scverse (scanpy + SnapATAC2 + muon) on brain10k.

Each stage is compared on shared cells with noise-floor-aware metrics, so a per-cell
neighbourhood change is caught while Leiden's own seed noise is not reported as a bug.

    python docs/benchmarks/stage_parity.py --scverse ../sc10k/results --ours /tmp/s7/rep1

Needs: anndata, zarr, scikit-learn, igraph, h5py, hdf5plugin (SnapATAC2 files use blosc).
Exit code 1 if any gate fails.
"""
import argparse
import random
import sys

import anndata as ad
import h5py
import igraph as ig
import numpy as np
import scipy.sparse as sp
import zarr
from anndata.io import read_elem
from sklearn.metrics import adjusted_rand_score
from sklearn.neighbors import NearestNeighbors

try:
    import hdf5plugin  # noqa: F401  (registers blosc for SnapATAC2 h5ad)
except ImportError:
    pass

FAILS = []


def gate(name, value, minimum):
    ok = value >= minimum
    print(f"  {'ok  ' if ok else 'FAIL'} {name}: {value:.4f} (min {minimum:.4f})")
    if not ok:
        FAILS.append(name)


def rows(G):
    G = G.tocsr()
    return [set(G.indices[G.indptr[i]:G.indptr[i + 1]]) - {i} for i in range(G.shape[0])]


def exact_sets(X, k=15):
    _, idx = NearestNeighbors(n_neighbors=k + 1).fit(X).kneighbors(X)
    return [set(r[1:]) for r in idx]


def recall(exact, graph_rows, k=15):
    return float(np.mean([len(e & g) / k for e, g in zip(exact, graph_rows)]))


def edge_jaccard(A, B):
    ea, eb = set(zip(*A.nonzero())), set(zip(*B.nonzero()))
    return len(ea & eb) / len(ea | eb)


def canon_corr_min(X, Y):
    X, Y = X - X.mean(0), Y - Y.mean(0)
    qx, _ = np.linalg.qr(X)
    qy, _ = np.linalg.qr(Y)
    return float(np.linalg.svd(qx.T @ qy, compute_uv=False).min())


def leiden(C, seed, res=1.0):
    """igraph Leiden (modularity) on a symmetric weighted graph; reference implementation."""
    C = C.tocoo()
    m = C.row < C.col
    g = ig.Graph(n=C.shape[0], edges=list(zip(C.row[m].tolist(), C.col[m].tolist())), directed=False)
    g.es["weight"] = C.data[m].tolist()
    random.seed(seed)
    ig.set_random_number_generator(random)
    return np.array(g.community_leiden(objective_function="modularity", weights="weight",
                                       resolution=res, n_iterations=-1).membership)


def binsym(G):
    G = G.tocsr().copy()
    G.setdiag(0)
    G.eliminate_zeros()
    G.data[:] = 1
    return ((G + G.T) > 0).astype(float)


def ari_floor(Cref, Cours, seeds=3):
    ref = [leiden(Cref, s) for s in range(seeds)]
    ours = [leiden(Cours, s) for s in range(seeds)]
    within = [adjusted_rand_score(ref[i], ref[j]) for i in range(seeds) for j in range(i + 1, seeds)]
    cross = [adjusted_rand_score(r, o) for r in ref for o in ours]
    return min(within), float(np.mean(cross)), min(cross)


def read_zarr(p):
    return ad.read_zarr(zarr.open_group(p, mode="r", use_consolidated=False))


def stage_cluster_gate(label, lab_ref, lab_ours, Cref, Cours):
    wmin, cmean, cmin = ari_floor(Cref, Cours)
    stored = adjusted_rand_score(lab_ref, lab_ours)
    print(f"  stored ARI {stored:.3f}; igraph floor: ref/ref min {wmin:.3f}, cross mean {cmean:.3f} min {cmin:.3f}")
    gate(f"{label} stored ARI vs cross-graph floor min - 0.05", stored, cmin - 0.05)


def rna(sv_dir, ours_dir):
    print("RNA")
    a = ad.read_h5ad(f"{sv_dir}/rna.h5ad")
    o = read_zarr(f"{ours_dir}/rna.zarr")
    cells = a.obs_names.intersection(o.obs_names)
    a, o = a[cells], o[cells]
    A, B = np.asarray(a.obsm["X_pca"]), np.asarray(o.obsm["X_pca"])
    gate("min per-PC |corr| (30 PCs)", min(abs(np.corrcoef(A[:, i], B[:, i])[0, 1]) for i in range(30)), 0.99)
    ex = exact_sets(A[:, :30])
    gate("kNN recall of ours vs exact on scverse PCs", recall(ex, rows(o.obsp["neighbors_distances"])), 0.95)
    gate("edge Jaccard of connectivities", edge_jaccard(a.obsp["connectivities"], o.obsp["neighbors_connectivities"]), 0.90)
    stage_cluster_gate("RNA", a.obs["leiden"].astype(str).values, o.obs["leiden"].astype(str).values,
                       a.obsp["connectivities"], o.obsp["neighbors_connectivities"])


def atac(sv_dir, ours_dir):
    print("ATAC")
    a = ad.read_h5ad(f"{sv_dir}/atac.h5ad", backed="r")
    o = read_zarr(f"{ours_dir}/atac.zarr")
    o = o[list(a.obs_names)]
    A, B = np.asarray(a.obsm["X_spectral"]), np.asarray(o.obsm["X_spectral"])
    print(f"  components: scverse {A.shape[1]}, ours {B.shape[1]}")
    gate("same number of components", float(A.shape[1] == B.shape[1]), 1.0)
    k = min(A.shape[1], B.shape[1])
    gate("min canonical correlation of spectral subspaces", canon_corr_min(A[:, :k], B[:, :k]), 0.99)
    ex = exact_sets(A)
    gate("exact-kNN overlap of ours vs scverse embedding", recall(ex, exact_sets(B[:, :k])), 0.95)
    Cs, Co = binsym(a.obsp["distances"]), binsym(o.obsp["neighbors_distances"])
    stage_cluster_gate("ATAC", a.obs["leiden"].astype(str).values, o.obs["leiden"].astype(str).values, Cs, Co)


def wnn(sv_dir, ours_dir):
    print("WNN")
    mu = h5py.File(f"{sv_dir}/multiome.h5mu", "r")
    ids = [x.decode() if isinstance(x, bytes) else x for x in mu["obs/_index"][:]]
    w = read_zarr(f"{ours_dir}/wnn.zarr")
    pos = {n: i for i, n in enumerate(ids)}
    common = [n for n in w.obs_names if n in pos]
    ia = np.array([pos[n] for n in common])
    ib = np.array([w.obs_names.get_loc(n) for n in common])
    Cs = read_elem(mu["obsp/wnn_connectivities"]).tocsr()[ia][:, ia]
    Co = w.obsp["wnn_connectivities"].tocsr()[ib][:, ib]
    # floors measured from muon seed-to-seed noise (seed 42 vs 1 and 2): corr .942/.947, Jaccard .843/.849
    gate("edge Jaccard of wnn_connectivities", edge_jaccard(Cs, Co), 0.83)
    ws = np.asarray(mu["obs/rna:mod_weight"][:])[ia]
    gate("RNA modality weight corr", float(np.corrcoef(ws, w.obs["rna_weight"].values[ib])[0, 1]), 0.92)
    lab_s = mu["obs/wnn_leiden/codes"][:][ia]
    stage_cluster_gate("WNN", lab_s, w.obs["wnn_leiden"].astype(str).values[ib], Cs, Co)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scverse", required=True, help="dir with rna.h5ad, atac.h5ad, multiome.h5mu")
    ap.add_argument("--ours", required=True, help="dir with rna.zarr, atac.zarr, wnn.zarr")
    ap.add_argument("--stages", default="rna,atac,wnn")
    args = ap.parse_args()
    for s in args.stages.split(","):
        {"rna": rna, "atac": atac, "wnn": wnn}[s](args.scverse, args.ours)
    print("\nFAILED: " + ", ".join(FAILS) if FAILS else "\nall gates passed")
    sys.exit(1 if FAILS else 0)
