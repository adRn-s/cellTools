import os
import re
import shutil
import subprocess
import sys
import time

import anndata
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score as ARI
from sklearn.metrics import normalized_mutual_info_score as NMI

S =os.path.dirname(os.path.abspath(__file__)); B = S + "/bench"
R = os.environ.get("CELLTOOLS_BIN_DIR", "/scratch/local/nano/home/bioinfo/cellTools/rust/target/release").rstrip("/") + "/"
D = os.environ.get("CELLTOOLS_DATA", "/scratch/local/nano/home/bioinfo/cellTools/data").rstrip("/") + "/"
INPUT = dict(
    brain10k=(D + "brain10k/10k_Human_Brain_MO_gemx_filtered_feature_bc_matrix.h5", B + "/in/brain10k.labels.tsv", "MT-"),
    haec=(D + "haec_multiome/lane3/GSM7120593_lane3_filtered_feature_bc_matrix.h5", None, "MT-"),
    dogma=(B + "/in/dogma.h5", None, "MT-"),
    bmmc=(B + "/in/bmmc.h5", B + "/in/bmmc.labels.tsv", "MT-"),
    shareseq=(B + "/in/shareseq.h5", B + "/in/shareseq.labels.tsv", "mt-"),
)
def run(cmd):
    t = time.time(); r = subprocess.run(cmd, capture_output=True, text=True, check=False); dt = time.time() - t
    if r.returncode: print("FAIL", cmd, r.stderr[-500:]); raise SystemExit(1)
    return dt, r.stderr
def downstream(store, ndims, labels, ref_leiden):
    args = [R + "cellNeighbors-rs", "-i", store, "-p", "4"] + (["--n-dims", ndims] if ndims else [])
    t1, err1 = run(args)
    t2, _ = run([R + "cellCluster-rs", "-i", store, "-p", "4"] if False else [R + "cellCluster-rs", "-i", store])
    a = anndata.read_zarr(store)
    lv = a.obs["leiden"].astype(str).values
    out = dict(t_nn=t1, t_leiden=t2, n_clusters=len(set(lv)), n_cells=a.n_obs,
               dims=int(re.search(r"d=(\d+)", err1).group(1)) if re.search(r"d=(\d+)", err1) else None)
    if labels is not None:
        lab = labels.reindex(a.obs_names); m = lab.notna().values
        out["ari"] = ARI(lab[m], lv[m]); out["nmi"] = NMI(lab[m], lv[m]); out["n_lab"] = int(m.sum())
    if ref_leiden is not None and len(ref_leiden) == len(lv):
        out["ari_vs_old"] = ARI(ref_leiden, lv)
    return out, lv
def main(name):
    h5, labf, mt = INPUT[name]
    labels = pd.read_csv(labf, sep="\t").set_index("barcode")["label"] if labf else None
    W = f"{B}/out/{name}"; shutil.rmtree(W, ignore_errors=True); os.makedirs(W)
    res = []
    def rna(tag, extra):
        out = f"{W}/{tag}.zarr"
        qc = f"{W}/{tag}.qc.zarr"
        run([R + "cellQC-rna-rs", "-i", h5, "-o", qc, "--mt-prefix", mt])
        dt, err = run([R + "cellRNA-rs", "-i", qc, "-o", out, "-p", "4"] + extra)
        return out, dt, err
    old, t_old, _ = rna("old", [])
    asy, t_asy, err_asy = rna("asy", ["--select-pcs", "asymptote"])
    n_asy = int(re.search(r"asymptote: (\d+) of", err_asy).group(1))
    ro, lo =downstream(old, None, labels, None); ro.update(config="old: 50 PCs, 2000 HVG", t_rna=t_old, pcs=50, hvg=2000); res.append(ro)
    for nd in (10, 20, 30):
        r, _ = downstream(old, str(nd), labels, lo); r.update(config=f"fixed {nd} PCs", t_rna=t_old, pcs=nd, hvg=2000); res.append(r)
    r, _ = downstream(asy, "auto-elbow", labels, lo); r.update(config="auto-elbow", t_rna=t_asy, pcs=r["dims"], hvg=2000); res.append(r)
    r, _ = downstream(asy, "auto-asymptote", labels, lo); r.update(config="auto-asymptote", t_rna=t_asy, pcs=n_asy, hvg=2000); res.append(r)
    for hv in (1000, 3000, 5000):
        st, t, _ = rna(f"hvg{hv}", ["--n-hvg", str(hv), "--select-pcs", "asymptote"])
        r, _ = downstream(st, "auto-asymptote", labels, lo); r.update(config=f"asymptote + {hv} HVG", t_rna=t, pcs=r["dims"], hvg=hv); res.append(r)
        r, _ = downstream(st, None, labels, lo); r.update(config=f"50 PCs + {hv} HVG", t_rna=t, pcs=50, hvg=hv); res.append(r)
        shutil.rmtree(st, ignore_errors=True)
    # identity of X_pca between old and asymptote runs
    xo = anndata.read_zarr(old).obsm["X_pca"]; xa = anndata.read_zarr(asy).obsm["X_pca"]
    ident = bool(np.array_equal(xo, xa))
    df = pd.DataFrame(res); df.insert(0, "dataset", name); df["xpca_identical_old_vs_asy"] = ident
    df.to_csv(f"{B}/res_{name}.tsv", sep="\t", index=False)
    print(df.to_string())
main(sys.argv[1])
