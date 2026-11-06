"""Export scverse UMAPs and labels (sc10k results) to one TSV. Run with the sc10k venv:

    cd ../sc10k && HDF5_PLUGIN_PATH=<hdf5plugin/plugins dir> .venv/bin/python <repo>/docs/benchmarks/export_scverse_umap.py
"""
from pathlib import Path

import anndata as ad
import mudata as md
import pandas as pd

R = "results/"
OUT = str(Path(__file__).resolve().parent / "scverse_umap.tsv.gz")
parts = []
for name, f, lab in (("rna", "rna.h5ad", "leiden"), ("atac", "atac.h5ad", "leiden")):
    a = ad.read_h5ad(R + f, backed="r")
    parts.append(pd.DataFrame({"barcode": a.obs_names, "analysis": name, "umap1": a.obsm["X_umap"][:, 0],
                               "umap2": a.obsm["X_umap"][:, 1], "cluster": a.obs[lab].astype(str).values,
                               "azimuth_broad": a.obs["azimuth_broad"].astype(str).values}))
m = md.read_h5mu(R + "multiome.h5mu", backed=True)
parts.append(pd.DataFrame({"barcode": m.obs_names, "analysis": "multiome", "umap1": m.obsm["X_umap"][:, 0],
                           "umap2": m.obsm["X_umap"][:, 1], "cluster": m.obs["wnn_leiden"].astype(str).values,
                           "azimuth_broad": m.obs["azimuth_broad"].astype(str).values if "azimuth_broad" in m.obs else "NA"}))
pd.concat(parts).to_csv(OUT, sep="\t", index=False)
print(pd.concat(parts).groupby("analysis").size())
