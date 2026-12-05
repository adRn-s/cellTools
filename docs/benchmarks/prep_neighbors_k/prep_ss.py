import sys, gzip
import anndata as ad, numpy as np, pandas as pd
M = "/scratch/local/nano/home/bioinfo/scdeeptools/data/shareseq"
W = "/scratch/local/nano/home/bioinfo/bench_k/stores"
for name, gsm in [("brain", "GSM4156599_brain"), ("skin", "GSM4156597_skin")]:
    a = ad.read_zarr(f"{M}/zarr/{name}.zarr")
    lab = pd.read_csv(f"{M}/raw/{gsm}_celltype.txt.gz", sep="\t").drop_duplicates("rna.bc").set_index("rna.bc")["celltype"]
    a.obs["n_fragments"] = np.asarray(a.X.sum(axis=1)).ravel()
    a.obs["TSS_enrichment"] = 10.0
    a.obs["label"] = lab.reindex(a.obs_names).astype(object).fillna("NA").values
    print(name, a.shape, (a.obs.label == "NA").sum(), "unlabelled; n_fragments median", a.obs.n_fragments.median())
    a = a[a.obs.label != "NA"].copy()
    a.write_zarr(f"{W}/ss_{name}.zarr")
