import os
import sys

import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

D = os.environ.get("CELLTOOLS_DATA", "/scratch/local/nano/home/bioinfo/cellTools/data").rstrip("/") + "/"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bench", "in") + "/"  # read by scrna_auto_bench.py

def write10x(path, m, barcodes, names, ids=None):
    # m: genes x cells csc, int
    m = sp.csc_matrix(m).astype(np.int32); m.sort_indices()
    ids = ids if ids is not None else names
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("data", data=m.data); g.create_dataset("indices", data=m.indices.astype(np.int64))
        g.create_dataset("indptr", data=m.indptr.astype(np.int64)); g.create_dataset("shape", data=np.array(m.shape, dtype=np.int32))
        g.create_dataset("barcodes", data=np.array([b.encode() for b in barcodes]))
        ft = g.create_group("features")
        ft.create_dataset("id", data=np.array([s.encode() for s in ids])); ft.create_dataset("name", data=np.array([s.encode() for s in names]))
        ft.create_dataset("feature_type", data=np.array([b"Gene Expression"] * len(names)))

def labels(name, bc, lab):
    pd.DataFrame(dict(barcode=bc, label=lab)).to_csv(OUT + name + ".labels.tsv", sep="\t", index=False)

which = sys.argv[1]
if which == "dogma":
    p = D + "dogma/raw/GSM5065525_LLL_CTRL_GExp_ATAC_filtered_"
    m = sio.mmread(p + "matrix.mtx.gz").tocsr()
    feat = pd.read_csv(p + "features.tsv.gz", sep="\t", header=None)
    bc = pd.read_csv(p + "barcodes.tsv.gz", header=None)[0].tolist()
    gex = (feat[2] == "Gene Expression").values
    write10x(OUT + "dogma.h5", m[gex], bc, feat[1][gex].tolist(), feat[0][gex].tolist())
elif which == "bmmc":
    a = anndata.read_h5ad(D + "bmmc/GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad", backed="r")
    gex = (a.var["feature_types"] == "GEX").values
    rng = np.random.default_rng(0)
    idx = np.sort(rng.choice(a.n_obs, 20000, replace=False))
    sub = a[idx, gex].to_memory()
    m = sub.layers["counts"].T
    write10x(OUT + "bmmc.h5", m, sub.obs_names.tolist(), sub.var_names.tolist())
    labels("bmmc", sub.obs_names.tolist(), sub.obs["cell_type"].astype(str).tolist())
elif which == "shareseq":
    df = pd.read_csv(D + "shareseq/raw/GSM4156610_brain.rna.counts.txt.gz", sep="\t", index_col=0)
    ct = pd.read_csv(D + "shareseq/raw/GSM4156599_brain_celltype.txt.gz", sep="\t")
    df.columns = [c.replace(",", ".") for c in df.columns]
    write10x(OUT + "shareseq.h5", df.values, df.columns.tolist(), df.index.tolist())
    mp = ct.drop_duplicates("rna.bc").set_index("rna.bc")["celltype"]
    bc = [b for b in df.columns if b in mp.index]
    print("labelled", len(bc), "of", df.shape[1])
    labels("shareseq", bc, [mp[b] for b in bc])
elif which == "brain10k":
    ct = pd.read_csv(D + "brain10k/extracted/cell_types/Azimuth/cell_types.csv")
    labels("brain10k", ct.barcode.tolist(), ct.coarse_cell_type.tolist())
    labels("brain10k_broad", ct.barcode.tolist(), ct.broad_cell_type.tolist())
