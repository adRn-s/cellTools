import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

M ="/scratch/local/nano/home/bioinfo/scdeeptools/data"
W = "/scratch/local/nano/home/bioinfo/bench_k/stores"

def store(path, names, reps, label):
    a = ad.AnnData(X=sp.csr_matrix((len(names), 1), dtype=np.float32))
    a.obs_names = names
    a.obs["label"] = pd.Categorical(label)
    for k, v in reps.items():
        a.obsm[k] = np.asarray(v, dtype=np.float64)
    a.write_zarr(path)

b = ad.read_h5ad(f"{M}/bmmc/GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad", backed="r")
names = b.obs_names.astype(str).tolist(); lab = b.obs["cell_type"].astype(str).values
store(f"{W}/bmmc_rna.zarr", names, {"X_pca": b.obsm["GEX_X_pca"]}, lab)
store(f"{W}/bmmc_atac.zarr", names, {"X_spectral": b.obsm["ATAC_lsi_red"]}, lab)
print("bmmc", len(names))

L = f"{M}/like_for_like"
r = ad.read_zarr(f"{L}/own_rna.zarr"); t = ad.read_zarr(f"{L}/own_atac.zarr")
d = pd.read_csv(f"{M}/brain10k/extracted/cell_types/Azimuth/cell_types.csv").set_index("barcode")["coarse_cell_type"]
bad = {"Coarse Not Confidently Annotated", "Low UMI Barcode", "Unassigned"}
d = d[~d.isin(bad)]
d = d[d.map(d.value_counts()) >= 20]
common = [n for n in r.obs_names if n in set(t.obs_names) and n in d.index]
print("brain10k", len(common), d.loc[common].value_counts().to_dict())
store(f"{W}/b10k_rna.zarr", common, {"X_pca": r[common].obsm["X_pca"]}, d.loc[common].values)
store(f"{W}/b10k_atac.zarr", common, {"X_spectral": t[common].obsm["X_spectral"]}, d.loc[common].values)
