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


def modularity(C, labels):
    """Newman-Girvan modularity of `labels` on the upper triangle of symmetric `C`."""
    U = C.tocoo()
    keep = U.row < U.col
    r, c, w = U.row[keep], U.col[keep], U.data[keep].astype(float)
    labels = np.asarray(labels)
    m = w.sum()
    inside = w[labels[r] == labels[c]].sum()
    strength = np.bincount(r, weights=w, minlength=len(labels)) + np.bincount(c, weights=w, minlength=len(labels))
    per_comm = np.bincount(np.unique(labels, return_inverse=True)[1], weights=strength)
    return float(inside / m - ((per_comm / (2 * m)) ** 2).sum())


def igraph_runs(C, seeds=10):
    """`seeds` igraph Leiden labellings of `C` with their modularities: the noise floor ours must sit inside."""
    runs = [leiden(C, s) for s in range(seeds)]
    return runs, [modularity(C, r) for r in runs]


def read_zarr(p):
    return ad.read_zarr(zarr.open_group(p, mode="r", use_consolidated=False))


def stage_cluster_gate(label, lab_ref, lab_ours, Cours):
    """Leiden labels are only defined up to seed noise, so compare to igraph on the same graph.

    Q: ours must reach the best igraph modularity of 10 seeds on our graph (within 0.01).
    ARI: ours vs the scverse labels must reach the lowest ARI vs the scverse labels over the same
    10 igraph runs, i.e. ours must be at least as close to scverse as the worst igraph seed.
    """
    runs, qs = igraph_runs(Cours)
    q_ours = modularity(Cours, lab_ours)
    ari_ours = adjusted_rand_score(lab_ref, lab_ours)
    aris = [adjusted_rand_score(lab_ref, r) for r in runs]
    print(f"  clusters: scverse {len(set(lab_ref))}, ours {len(set(lab_ours))}, igraph {min(len(set(r)) for r in runs)}-{max(len(set(r)) for r in runs)}")
    print(f"  Q on our graph: ours {q_ours:.4f}, igraph 10 seeds mean {np.mean(qs):.4f} max {max(qs):.4f}")
    print(f"  ARI vs scverse: ours {ari_ours:.3f}, igraph 10 seeds min {min(aris):.3f} mean {np.mean(aris):.3f} max {max(aris):.3f}")
    gate(f"{label} modularity vs igraph best-of-10 - 0.01", q_ours, max(qs) - 0.01)
    gate(f"{label} ARI vs scverse vs lowest igraph-seed ARI", ari_ours, min(aris))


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
                       o.obsp["neighbors_connectivities"])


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
    stage_cluster_gate("ATAC", a.obs["leiden"].astype(str).values, o.obs["leiden"].astype(str).values,
                       o.obsp["neighbors_connectivities"])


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
    stage_cluster_gate("WNN", lab_s, w.obs["wnn_leiden"].astype(str).values[ib], Co)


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
