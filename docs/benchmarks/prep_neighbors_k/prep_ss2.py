import anndata as ad
import numpy as np
import scipy.sparse as sp

W ="/scratch/local/nano/home/bioinfo/bench_k/stores"
for s in ["brain", "skin"]:
    a = ad.read_zarr(f"{W}/ss_{s}.zarr")
    ok = np.isfinite(a.obsm["X_spectral"]).all(axis=1)
    b = ad.AnnData(X=sp.csr_matrix((int(ok.sum()), 1), dtype=np.float32))
    b.obs_names = a.obs_names[ok]
    b.obs["label"] = a.obs["label"].astype(str).values[ok]
    b.obsm["X_spectral"] = a.obsm["X_spectral"][ok]
    b.write_zarr(f"{W}/ss{s}_atac.zarr"); print(s, b.shape, b.obs.label.nunique())
