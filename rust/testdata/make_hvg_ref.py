"""Writes hvg_ref.txt: a synthetic count matrix and scanpy reference values for rust/src/hvg.rs tests.

Run with a scanpy environment (scanpy 1.12.5 used): python make_hvg_ref.py hvg_ref.txt
Format: `dims n g`, `x i j v` count triplets, `col NAME v...` per-gene columns (nan allowed),
`set NAME j...` gene index sets.
"""
import sys
import warnings

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp

warnings.filterwarnings("ignore")
rng = np.random.default_rng(7)
n, g, ntop = 150, 300, 60
depth = rng.lognormal(0, 0.4, n)
mu = rng.lognormal(-1.2, 1.3, g)
phi = rng.lognormal(-1.0, 0.8, g)  # NB overdispersion
lam = np.outer(depth, mu)
r = 1.0 / phi
X = rng.negative_binomial(r, r / (r + lam)).astype(np.float32)
X[:, :3] = 0
X[0, :3] = [1, 1, 1]  # near-empty genes
keep = X.sum(0) > 0
X = X[:, keep]
g = X.shape[1]
tot = X.sum(1)
assert (tot > 0).all()


def fresh():
    return ad.AnnData(sp.csr_matrix(X.copy()))


out = []
out.append(f"dims {n} {g}")
ii, jj = np.nonzero(X)
for i, j in zip(ii, jj):
    out.append(f"x {i} {j} {int(X[i, j])}")


def col(name, v):
    out.append("col " + name + " " + " ".join("nan" if not np.isfinite(x) else repr(float(x)) for x in v))


def sset(name, mask):
    out.append("set " + name + " " + " ".join(str(j) for j in np.nonzero(mask)[0]))


# seurat_v3 on counts
a = fresh()
sc.pp.highly_variable_genes(a, flavor="seurat_v3", n_top_genes=ntop)
col("v3_variances_norm", a.var["variances_norm"].values)
sset("v3_top", a.var["highly_variable"].values)

# normalized flavors
for flavor in ("seurat", "cell_ranger"):
    a = fresh()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, flavor=flavor, n_top_genes=ntop)
    col(flavor + "_dispersions", a.var["dispersions"].values)
    col(flavor + "_dispersions_norm", a.var["dispersions_norm"].values)
    sset(flavor + "_top", a.var["highly_variable"].values)
a = fresh()
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
sc.pp.highly_variable_genes(a, flavor="seurat")  # default cutoffs 0.0125 / 3 / 0.5
sset("seurat_cutoffs", a.var["highly_variable"].values)

# pearson residuals
a = fresh()
sc.experimental.pp.highly_variable_genes(a, flavor="pearson_residuals", n_top_genes=ntop, theta=100)
col("pearson_residual_variances", a.var["residual_variances"].values)
sset("pearson_top", a.var["highly_variable"].values)

open(sys.argv[1], "w").write("\n".join(out) + "\n")
