#!/usr/bin/env python
"""Does cellSpectral-atac gain from dropping its first component (the depth axis) on brain10k peaks, end to end?

Variants of X_spectral (one cellSpectral-atac run per seed, the variants are column slices of the same run):
  spectral        as written (50 components)
  spectral_2_30   first component dropped, columns 2..30 (29 left)
  spectral_2_50   first component dropped, columns 2..50 (49 left)
ATAC path: cellNeighbors -k 15 + cellCluster (defaults, --seed s). WNN path: cellRNA PCA (30 PCs) + the variant, cellWNN
(Seurat kernels, L2, --seed s) + cellCluster on wnn_connectivities. Seeds 0-4, one run per seed (embedding, kNN, Leiden and
WNN bandwidth seeds all move together).

Metrics: ARI of the clusters against sc10k A, r10k and vi10k (`*_leiden_r1_k15`) and Azimuth broad labels (also AMI);
kNN-set overlap with the sc10k (A/atac.h5ad obsp n15_distances) and r10k (atac_k15_nn_idx.tsv.gz) graphs on shared cells,
|ours and ref| / 15 on the subgraph of shared cells; WNN: RNA weight (mean, correlation with sc10k and r10k), edge Jaccard
against the sc10k (wnn15_connectivities) and r10k (wnn_k15_nn_idx, symmetrised) graphs; depth: eta^2 of log1p(peak counts)
by cluster (share of depth variance the clusters explain), the same after removing the Azimuth class means, and the largest
|z| of a cluster's mean depth (clusters >= 50 cells). The same depth numbers are given for the three references' own clusters.

    python docs/benchmarks/spectral_drop_comp1.py WORKDIR [DATA_DIR] [--bin-dir DIR] [--seeds 0 1 2 3 4] [-p 16]

Output: spectral_drop_comp1.tsv (long: path, variant, seed, metric, value) next to this script.
"""
import argparse
import shutil
import subprocess
import sys
from pathlib import Path

import anndata as ad
import h5py
import hdf5plugin  # noqa: F401
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from atac_embedding_diag import brain10k_peaks  # noqa: E402
from bench_pipeline import ami_macro_f1  # noqa: E402
from spectral_n_features import read_store  # noqa: E402

ROOT = HERE.parents[1]
BIO = Path("/scratch/local/nano/home/bioinfo")
K = 15
VARIANTS = {"spectral": slice(0, 50), "spectral_2_30": slice(1, 30), "spectral_2_50": slice(1, 50)}


def run(*cmd):
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, check=False)
    if r.returncode:
        raise SystemExit(f"{Path(str(cmd[0])).name} failed: {r.stderr[-600:]}")


def labels_of(path, col, sep="\t"):
    s = pd.read_csv(path, sep=sep, index_col=0)[col].dropna()
    return pd.Series(s.to_numpy().astype(int).astype(str), index=s.index)


def eta2(depth, lab):
    """Share of the variance of `depth` explained by the cluster labels."""
    d = pd.Series(depth)
    g = d.groupby(np.asarray(lab))
    return float((g.size() * (g.mean() - d.mean()) ** 2).sum() / ((d - d.mean()) ** 2).sum())


def depth_metrics(depth, lab, az):
    lab = np.asarray(lab)
    out = dict(depth_eta2=eta2(depth, lab))
    have = pd.notna(az)
    d = pd.Series(depth[have])
    resid = (d - d.groupby(az[have]).transform("mean")).to_numpy()
    out["depth_eta2_within_azimuth"] = eta2(resid, lab[have])
    g = pd.Series(depth).groupby(lab)
    big = g.size() >= 50
    z = ((g.mean() - depth.mean()) / depth.std())[big]
    out["depth_max_abs_z"] = float(z.abs().max())
    return out


def sub_rows(G, pos):
    """Neighbour sets (self removed) of the rows `pos` of a sparse graph, restricted to the columns `pos`."""
    G = sp.csr_matrix(G)[pos][:, pos].tolil()
    G.setdiag(0)
    G = G.tocsr()
    G.eliminate_zeros()
    return G


def knn_overlap(ref, ours):
    """Mean over cells of |kNN_ref and kNN_ours| / 15 (both graphs restricted to the shared cells)."""
    ref, ours = sub_rows(ref, np.arange(ref.shape[0])), sub_rows(ours, np.arange(ours.shape[0]))
    return float(np.mean([len(set(ref.indices[ref.indptr[i]:ref.indptr[i + 1]]) &
                              set(ours.indices[ours.indptr[i]:ours.indptr[i + 1]])) / K for i in range(ref.shape[0])]))


def edge_jaccard(A, B):
    A, B = sub_rows(A, np.arange(A.shape[0])), sub_rows(B, np.arange(B.shape[0]))
    ea, eb = set(zip(*A.nonzero())), set(zip(*B.nonzero()))
    return len(ea & eb) / len(ea | eb)


def r_graph(path, names, sym=True):
    idx = pd.read_csv(path, sep="\t", index_col=0).reindex(names)
    n = len(names)
    rows = np.repeat(np.arange(n), idx.shape[1])
    cols = idx.to_numpy().ravel() - 1  # 1-based, nn1 = self
    G = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    return (G + G.T > 0).astype(np.float32) if sym else G


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work", type=Path)
    ap.add_argument("data", type=Path, nargs="?", default=BIO / "scdeeptools" / "data")
    ap.add_argument("--bin-dir", type=Path, default=BIO / "scdeeptools" / "rust" / "target" / "release")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("-p", "--threads", type=int, default=16)
    ap.add_argument("--out", type=Path, default=HERE / "spectral_drop_comp1.tsv")
    a = ap.parse_args()
    b, t = a.bin_dir, a.threads
    w = a.work
    w.mkdir(parents=True, exist_ok=True)
    d = a.data / "brain10k"
    pfx = d / "10k_Human_Brain_MO_gemx_"
    pk, az = brain10k_peaks(w, a.data, b, t)

    # RNA once (cellRNA is deterministic)
    rna = w / "rna.zarr"
    if not rna.exists():
        run(b / "cellQC-rna-rs", "-i", f"{pfx}filtered_feature_bc_matrix.h5", "-o", w / "rna.qc.zarr")
        run(b / "cellRNA-rs", "-i", w / "rna.qc.zarr", "-o", rna, "-p", t)

    full = read_store(pk)
    gate = full.obs["pass_qc"].to_numpy().astype(bool)
    depth_all = np.log1p(np.asarray(full.X.sum(axis=1)).ravel())
    names_all = pd.Index(full.obs_names)
    base = w / "atac_base.zarr"
    shutil.rmtree(base, ignore_errors=True)
    shutil.copytree(pk, base)

    refs = dict(
        atac=dict(sc10k=labels_of(BIO / "sc10k/results/A/clusters.tsv.gz", "atac_leiden_r1_k15"),
                  r10k=labels_of(BIO / "r10k/results/clusters.tsv.gz", "atac_leiden_r1_k15"),
                  vi10k=labels_of(BIO / "vi10k/results/atac_clusters.tsv", "atac_leiden_r1_k15")),
        wnn=dict(sc10k=labels_of(BIO / "sc10k/results/A/clusters.tsv.gz", "wnn_leiden_r1_k15"),
                 r10k=labels_of(BIO / "r10k/results/clusters.tsv.gz", "wnn_leiden_r1_k15"),
                 vi10k=labels_of(BIO / "vi10k/results/wnn_clusters.tsv", "wnn_leiden_r1_k15")))
    azs = az.reindex(names_all)
    rows = []

    def add(path, variant, seed, metric, v):
        rows.append((path, variant, seed, metric, float(v)))

    # yardstick: depth explained by the references' own clusters
    for path, dd in refs.items():
        for r, lab in dd.items():
            c = names_all[names_all.isin(lab.index)]
            dep = depth_all[names_all.isin(lab.index)]
            for m, v in depth_metrics(dep, lab.reindex(c).to_numpy(), azs.reindex(c).to_numpy()).items():
                add(path, f"ref_{r}", -1, m, v)

    r_atac_idx = pd.read_csv(BIO / "r10k/results/atac_k15_nn_idx.tsv.gz", sep="\t", index_col=0)
    r_wnn_idx_path = BIO / "r10k/results/wnn_k15_nn_idx.tsv.gz"
    r_w = pd.read_csv(BIO / "r10k/results/wnn_weights.tsv.gz", sep="\t", index_col=0)["RNA.weight_k15"]
    sc_w = pd.read_csv(BIO / "sc10k/results/A/wnn_weights.tsv.gz", sep="\t", index_col=0)["rna"]
    with h5py.File(BIO / "sc10k/results/A/atac.h5ad", "r") as f:
        sc_obs = read_elem(f["obs"]).index
        sc_atac = read_elem(f["obsp/n15_distances"]).tocsr()
    with h5py.File(BIO / "sc10k/results/A/wnn.h5mu", "r") as f:
        sc_wnn_obs = read_elem(f["obs"]).index
        sc_wnn = read_elem(f["obsp/wnn15_connectivities"]).tocsr()
    r_wnn_names = pd.read_csv(r_wnn_idx_path, sep="\t", index_col=0, usecols=[0, 1]).index
    r_atac_names = r_atac_idx.index
    r_atac_g = r_graph(BIO / "r10k/results/atac_k15_nn_idx.tsv.gz", r_atac_names, sym=False)  # directed kNN sets
    r_wnn_g = r_graph(r_wnn_idx_path, r_wnn_names)

    # yardstick: references against each other and against Azimuth (same shared cells, same metrics)
    for path, dd in refs.items():
        for r, rl in dd.items():
            c = rl.index[rl.index.isin(azs.dropna().index)]
            add(path, f"ref_{r}", -1, "ari_azimuth", adjusted_rand_score(azs.reindex(c), rl.reindex(c)))
    sh = sc_obs[sc_obs.isin(r_atac_names)]
    add("atac", "ref_sc10k_vs_r10k", -1, "knn_overlap", knn_overlap(
        sp.csr_matrix(r_atac_g)[r_atac_names.get_indexer(sh)][:, r_atac_names.get_indexer(sh)],
        sp.csr_matrix(sc_atac)[sc_obs.get_indexer(sh)][:, sc_obs.get_indexer(sh)]))
    sh = sc_wnn_obs[sc_wnn_obs.isin(r_wnn_names)]
    pr, ps = r_wnn_names.get_indexer(sh), sc_wnn_obs.get_indexer(sh)
    add("wnn", "ref_sc10k_vs_r10k", -1, "edge_jaccard", edge_jaccard(
        (sp.csr_matrix(r_wnn_g)[pr][:, pr] > 0).astype(np.float32), (sp.csr_matrix(sc_wnn)[ps][:, ps] > 0).astype(np.float32)))

    for s in a.seeds:
        st = w / f"spectral_{s}.zarr"
        shutil.rmtree(st, ignore_errors=True)
        shutil.copytree(base, st)
        run(b / "cellSpectral-atac-rs", "-i", st, "--seed", s, "-p", t)
        emb_full = np.asarray(read_store(st).obsm["X_spectral"])
        for v, cols in VARIANTS.items():
            emb = emb_full[:, cols]
            r1 = abs(float(np.corrcoef(emb[gate, 0], depth_all[gate])[0, 1]))
            add("atac", v, s, "first_col_depth_abs_r", r1)
            ast = w / f"atac_{v}_{s}.zarr"
            shutil.rmtree(ast, ignore_errors=True)
            m = ad.AnnData(obs=pd.DataFrame(index=full.obs_names.astype(str)))
            m.obsm["X_spectral"] = np.ascontiguousarray(emb, dtype=np.float64)
            m.write_zarr(str(ast))
            # ---- ATAC path
            run(b / "cellNeighbors-rs", "-i", ast, "--use-rep", "X_spectral", "-k", K, "-p", t)
            run(b / "cellCluster-rs", "-i", ast, "--seed", s, "-p", t)
            o = read_store(ast)
            ok = o.obs["leiden"].notna().to_numpy() & (o.obs["leiden"].astype(str) != "-1").to_numpy()
            lab = o.obs["leiden"].astype(str).where(ok)
            add("atac", v, s, "clusters", lab.nunique())
            dist = o.obsp["neighbors_distances"]
            for r, rl in refs["atac"].items():
                c = o.obs_names[ok & o.obs_names.isin(rl.index)]
                add("atac", v, s, f"ari_{r}", adjusted_rand_score(rl.reindex(c), lab.reindex(c)))
            c = o.obs_names[ok & azs.notna().to_numpy()]
            add("atac", v, s, "ari_azimuth", adjusted_rand_score(azs.reindex(c), lab.reindex(c)))
            add("atac", v, s, "ami_azimuth", adjusted_mutual_info_score(azs.reindex(c), lab.reindex(c)))
            for m_, v_ in depth_metrics(depth_all[ok], lab[ok].to_numpy(), azs.to_numpy()[ok]).items():
                add("atac", v, s, m_, v_)
            for rname, ref_g, ref_names in (("sc10k", sc_atac, sc_obs), ("r10k", r_atac_g, r_atac_names)):
                shared = o.obs_names[ok & o.obs_names.isin(ref_names)]
                po, pr = o.obs_names.get_indexer(shared), ref_names.get_indexer(shared)
                ref_sub = sp.csr_matrix(ref_g)[pr][:, pr]
                add("atac", v, s, f"knn_overlap_{rname}", knn_overlap(ref_sub, sp.csr_matrix(dist)[po][:, po]))
            # ---- WNN path
            wst = w / f"wnn_{v}_{s}.zarr"
            shutil.rmtree(wst, ignore_errors=True)
            run(b / "cellWNN-rs", "--input1", rna, "--input2", ast, "--n-dims1", 30, "--seed", s, "-o", wst, "-p", t)
            run(b / "cellCluster-rs", "-i", wst, "--graph", "wnn_connectivities", "--key-added", "wnn_leiden", "--seed", s, "-p", t)
            o = read_store(wst)
            ok = o.obs["wnn_leiden"].notna().to_numpy() & (o.obs["wnn_leiden"].astype(str) != "-1").to_numpy()
            lab = o.obs["wnn_leiden"].astype(str).where(ok)
            add("wnn", v, s, "clusters", lab.nunique())
            add("wnn", v, s, "rna_weight_mean", o.obs["rna_weight"][ok].mean())
            for rname, ref_w in (("sc10k", sc_w), ("r10k", r_w)):
                c = o.obs_names[ok & o.obs_names.isin(ref_w.index)]
                add("wnn", v, s, f"rna_weight_corr_{rname}", np.corrcoef(ref_w.reindex(c), o.obs["rna_weight"].reindex(c))[0, 1])
            for r, rl in refs["wnn"].items():
                c = o.obs_names[ok & o.obs_names.isin(rl.index)]
                add("wnn", v, s, f"ari_{r}", adjusted_rand_score(rl.reindex(c), lab.reindex(c)))
            azo = azs.reindex(o.obs_names)
            c = o.obs_names[ok & azo.notna().to_numpy()]
            add("wnn", v, s, "ari_azimuth", adjusted_rand_score(azs.reindex(c), lab.reindex(c)))
            ami, mf1 = ami_macro_f1(lab.reindex(c).to_numpy(), azs.reindex(c).to_numpy().astype(str))
            add("wnn", v, s, "ami_azimuth", ami)
            add("wnn", v, s, "macro_f1_broad", mf1)
            dep_o = pd.Series(depth_all, index=names_all).reindex(o.obs_names).to_numpy()
            for m_, v_ in depth_metrics(dep_o[ok], lab[ok].to_numpy(), azo.to_numpy()[ok]).items():
                add("wnn", v, s, m_, v_)
            Co = sp.csr_matrix(o.obsp["wnn_connectivities"])
            for rname, ref_g, ref_names in (("sc10k", sc_wnn, sc_wnn_obs), ("r10k", r_wnn_g, r_wnn_names)):
                shared = o.obs_names[ok & o.obs_names.isin(ref_names)]
                po, pr = o.obs_names.get_indexer(shared), ref_names.get_indexer(shared)
                ref_sub = ((sp.csr_matrix(ref_g)[pr][:, pr]) > 0).astype(np.float32)
                add("wnn", v, s, f"edge_jaccard_{rname}", edge_jaccard(ref_sub, (Co[po][:, po] > 0).astype(np.float32)))
            print(f"seed {s} {v} done", flush=True)
            for p in (ast, wst):
                shutil.rmtree(p, ignore_errors=True)
        pd.DataFrame(rows, columns=["path", "variant", "seed", "metric", "value"]).to_csv(a.out, sep="\t", index=False)
        shutil.rmtree(st, ignore_errors=True)

    df = pd.DataFrame(rows, columns=["path", "variant", "seed", "metric", "value"])
    df.to_csv(a.out, sep="\t", index=False)
    agg = df[df.seed >= 0].groupby(["path", "metric", "variant"])["value"].agg(["mean", "std"]).round(4).unstack("variant")
    print(agg.to_string())


if __name__ == "__main__":
    main()
