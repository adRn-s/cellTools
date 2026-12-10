"""Compare cellRNA stores written with different --hvg-* settings (see hvg_methods_brain10k.md).

Usage: python compare_hvg_methods.py default seurat ...   (reads data/hvg/<name>.zarr; the first
argument named `default` is the reference). Needs scanpy, anndata, scikit-learn, igraph, leidenalg-free
Leiden (flavor=igraph)."""
import sys
import warnings

import anndata as ad
import numpy as np
import scanpy as sc
from sklearn.metrics import adjusted_rand_score as ari

warnings.filterwarnings("ignore")
names = sys.argv[1:]
S = {}
for n in names:
    a = ad.read_zarr(f"data/hvg/{n}.zarr")
    S[n] = a
base = S["default"]
hb = base.var["highly_variable"].values
print("name n_hvg jaccard_vs_seurat_v3 pc_subspace_cos(first10) ARI_leiden_vs_default n_clusters")
def clus(a):
    sc.pp.neighbors(a, use_rep="X_pca", n_neighbors=15, random_state=0)
    sc.tl.leiden(a, resolution=1.0, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    return a.obs["leiden"].values
cb = clus(base)
Qb = np.linalg.qr(base.obsm["X_pca"][:, :10])[0]
for n in names:
    a = S[n]; h = a.var["highly_variable"].values
    j = (h & hb).sum() / (h | hb).sum()
    Q = np.linalg.qr(a.obsm["X_pca"][:, :10])[0]
    cos = np.linalg.svd(Qb.T @ Q, compute_uv=False).mean()
    c = clus(a) if n != "default" else cb
    print(n, int(h.sum()), f"{j:.3f}", f"{cos:.3f}", f"{ari(cb, c):.3f}", len(set(c)))
# pairwise jaccard of top-n sets
print("pairwise jaccard")
H = {n: S[n].var["highly_variable"].values for n in names}
print("   " + " ".join(names))
for x in names:
    print(x, " ".join(f"{(H[x]&H[y]).sum()/(H[x]|H[y]).sum():.2f}" for y in names))
