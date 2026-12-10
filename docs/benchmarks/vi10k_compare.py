#!/usr/bin/env python
"""cellTools against ../vi10k (Scanpy + muon + scVI/MultiVI on the same 10x brain 10k), the whole comparison.

    python docs/benchmarks/vi10k_compare.py REPDIR [--bin-dir DIR] [--work DIR] [--seeds 0 1 2 3 4] [-p 16]

REPDIR is one bench_pipeline.py repeat (rna.zarr, atac.zarr, wnn.zarr). Output: vi10k_compare.tsv, long format
(section, modality, setting, metric, value, n). Sections:

  clusters     ARI of cellTools' Leiden clusters (k=15, resolution 1) against vi10k's, for k=15 and k=20, r1.0 and r0.8 labels
  graph        kNN-set overlap (k=15, shared cells) of cellTools' stored graph against the exact kNN on vi10k's own embeddings
               (RNA PCA 1:30, ATAC LSI 2:30)
  vi_emb       cellNeighbors + cellCluster + cellWNN run on vi10k's embeddings (isolates graph construction and clustering from the
               embedding): ARI against vi10k's clusters, 5 seeds, restarts 10 and 1, plus seed-vs-seed ARI
  weights      WNN RNA weight of cellTools (own embeddings, and on vi10k's embeddings) against vi10k's rna:w_k15 / rna:w_k20
  models       scVI / MultiVI clusters against cellTools and against vi10k's classical clusters, and each against Azimuth
  depth        |Pearson r| of the first components with the raw fragment count: vi10k LSI (stored), cellTools spectral
"""
import argparse
import shutil
import subprocess
from itertools import combinations
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import zarr
from scipy.stats import pearsonr
from sklearn.metrics import adjusted_rand_score as ari
from sklearn.neighbors import NearestNeighbors

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BIO = HERE.parents[2]
VI = BIO / "vi10k" / "results"
AZ = BIO / "scdeeptools" / "data" / "brain10k" / "extracted" / "cell_types" / "Azimuth" / "cell_types.csv"
K = 15
SETTINGS = {"def": (10, 10), "single": (1, 1)}  # name -> (restarts, seed spacing)


def read_store(p):
    return ad.read_zarr(zarr.open_group(str(p), mode="r", use_consolidated=False))


def tsv(path, **kw):
    return pd.read_csv(path, sep="\t", index_col=0, **kw)


def labels(df, col):
    s = df[col].dropna()
    return pd.Series(s.to_numpy().astype(int).astype(str), index=s.index)


def shared_ari(a, b):
    sh = a.index.intersection(b.index)
    return float(ari(a[sh], b[sh])), len(sh)


def ours_knn(a, key):
    """barcode -> set of the K nearest neighbours of a stored distance graph (self removed)."""
    d = a.obsp[key].tocsr()
    bc = a.obs_names.to_numpy()
    out = {}
    for i in range(d.shape[0]):
        s, e = d.indptr[i], d.indptr[i + 1]
        cols, v = d.indices[s:e], d.data[s:e]
        m = cols != i
        out[bc[i]] = {bc[j] for j in cols[m][np.argsort(v[m])[:K]]}
    return out


def exact_knn(emb, names):
    idx = NearestNeighbors(n_neighbors=K + 1).fit(emb).kneighbors(emb, return_distance=False)[:, 1:]
    names = np.asarray(names)
    return {names[i]: set(names[idx[i]]) for i in range(len(names))}


def overlap(a, b):
    sh = set(a) & set(b)
    f = [len(a[c] & sh & b[c]) / min(len(a[c] & sh), len(b[c] & sh)) for c in sh if a[c] & sh and b[c] & sh]
    return float(np.mean(f)), len(sh)


def run(*cmd):
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, check=False)
    if r.returncode:
        raise SystemExit(f"{Path(str(cmd[0])).name} failed: {r.stderr[-500:]}")
    return r.stderr


def write_store(path, names, **obsm):
    shutil.rmtree(path, ignore_errors=True)
    a = ad.AnnData(obs=pd.DataFrame(index=pd.Index(list(names), dtype=str)))
    for k, v in obsm.items():
        a.obsm[k] = np.asarray(v, dtype=np.float64)
    a.write_zarr(path)


def cluster_runs(bins, store, graph, tag, seeds, threads):
    """Leiden at resolution 1 for each setting and seed as obs columns f'{tag}_{setting}_s{seed}'; returns {setting: [Series]}."""
    for setting, (restarts, step) in SETTINGS.items():
        for s in seeds:
            run(bins / "cellCluster-rs", "-i", store, "--graph", graph, "--key-added", f"{tag}_{setting}_s{s}", "--seed", s * step,
                "--restarts", restarts, "--min-cluster-size", 0, "--resolution", 1, "-p", threads)
    obs = read_store(store).obs
    return {st: [obs[f"{tag}_{st}_s{s}"].astype(str) for s in seeds] for st in SETTINGS}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rep", type=Path)
    ap.add_argument("--bin-dir", type=Path, default=BIO / "scdeeptools" / "rust" / "target" / "release")
    ap.add_argument("--work", type=Path, default=Path("/tmp") / "vi10k_compare")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--out", type=Path, default=HERE / "vi10k_compare.tsv")
    ap.add_argument("-p", "--threads", type=int, default=16)
    a = ap.parse_args()
    bins, w = a.bin_dir, a.work
    shutil.rmtree(w, ignore_errors=True)
    w.mkdir(parents=True)
    rows = []

    def add(section, modality, setting, metric, value, n=""):
        rows.append((section, modality, setting, metric, round(float(value), 4), n))

    rna, atac, wnn = (read_store(a.rep / f"{m}.zarr") for m in ("rna", "atac", "wnn"))
    ours = {"rna": rna.obs["leiden"].astype(str), "atac": atac.obs["leiden"].astype(str), "wnn": wnn.obs["wnn_leiden"].astype(str)}
    ours = {m: s[s != "-1"] for m, s in ours.items()}
    vi = {m: tsv(VI / f"{m}_clusters.tsv") for m in ("rna", "atac", "wnn")}
    az = pd.read_csv(AZ).set_index("barcode")["broad_cell_type"]

    # 1. clusters
    for m in ("rna", "atac", "wnn"):
        for col in vi[m].columns:
            r, n = shared_ari(ours[m], labels(vi[m], col))
            add("clusters", m, col.replace(f"{m}_", ""), "ari_cellTools_k15_r1", r, n)
        add("clusters", m, "cellTools", "n_clusters", ours[m].nunique(), len(ours[m]))
        add("clusters", m, "vi10k_r1_k15", "n_clusters", labels(vi[m], f"{m}_leiden_r1_k15").nunique())

    # 2. graph overlap against exact kNN on vi10k's embeddings
    pca = tsv(VI / "rna_pca.tsv.gz")
    lsi = tsv(VI / "atac_lsi.tsv.gz")
    vi_emb = {"rna": (pca.iloc[:, :30], rna, "neighbors_distances"), "atac": (lsi.iloc[:, 1:30], atac, "neighbors_distances")}
    for m, (emb, a_, key) in vi_emb.items():
        o, n = overlap(ours_knn(a_, key), exact_knn(emb.to_numpy(), emb.index))
        add("graph", m, "cellTools_graph_vs_exact_kNN_on_vi10k_embedding", "knn_overlap_k15", o, n)

    # 3. cellTools' graph and clustering on vi10k's embeddings
    emb_store = {"rna": ("X_pca", pca.iloc[:, :30]), "atac": ("X_lsi_2_30", lsi.iloc[:, 1:30])}
    for m, (rep, emb) in emb_store.items():
        st = w / f"vi_{m}.zarr"
        write_store(st, emb.index, **{rep: emb.to_numpy()})
        for k in (15, 20):
            run(bins / "cellNeighbors-rs", "-i", st, "--use-rep", rep, "-k", k, "--key", f"ct{k}", "-p", a.threads)
            runs = cluster_runs(bins, st, f"ct{k}_connectivities", f"k{k}", a.seeds, a.threads)
            ref = labels(vi[m], f"{m}_leiden_r1" + ("" if k == 20 else "_k15"))
            for setting, labs in runs.items():
                aris = [shared_ari(pd.Series(x.to_numpy(), index=x.index), ref)[0] for x in labs]
                add("vi_emb", m, f"k{k}_{setting}", "ari_vs_vi10k_mean", np.mean(aris), len(ref))
                add("vi_emb", m, f"k{k}_{setting}", "ari_vs_vi10k_seed0", aris[0])
                pair = [float(ari(x, y)) for x, y in combinations(labs, 2)]
                add("vi_emb", m, f"k{k}_{setting}", "seed_vs_seed_ari_mean", np.mean(pair))
    # WNN on vi10k's embeddings: muon-style and Seurat-style kernels
    wref = labels(vi["wnn"], "wnn_leiden_r1_k15")
    vw = tsv(VI / "wnn_weights.tsv.gz")
    # vi10k: muon's WNN on L2-normalised embeddings = muon kernels with L2 on ("muon_l2"); "muon" is muon parity without L2, "seurat" the defaults
    for mode, flags in (("muon_l2", ["--muon"]), ("muon", ["--no-l2-norm", "--muon"]), ("seurat", [])):
        out = w / f"vi_wnn_{mode}.zarr"
        shutil.rmtree(out, ignore_errors=True)
        run(bins / "cellWNN-rs", "--input1", w / "vi_rna.zarr", "--input2", w / "vi_atac.zarr", "--rep1", "X_pca", "--rep2", "X_lsi_2_30",
            "--name1", "rna", "--name2", "atac", "-k", K, "--n-dims1", 30, *flags, "-o", out, "-p", a.threads)
        runs = cluster_runs(bins, out, "wnn_connectivities", f"wnn_{mode}", a.seeds, a.threads)
        for setting, labs in runs.items():
            aris = [shared_ari(pd.Series(x.to_numpy(), index=x.index), wref)[0] for x in labs]
            add("vi_emb", "wnn", f"{mode}_{setting}", "ari_vs_vi10k_mean", np.mean(aris), len(wref))
        ob = read_store(out).obs
        sh = ob.index.intersection(vw.index)
        add("weights", "wnn", f"cellWNN_{mode}_on_vi10k_embeddings", "pearson_rna_weight_vs_vi10k_k15",
            pearsonr(ob.loc[sh, "rna_weight"], vw.loc[sh, "rna:w_k15"])[0], len(sh))
        add("weights", "wnn", f"cellWNN_{mode}_on_vi10k_embeddings", "mean_rna_weight", ob["rna_weight"].mean())
    # own embeddings
    sh = wnn.obs.index.intersection(vw.index)
    for col in ("rna:w_k15", "rna:w_k20"):
        add("weights", "wnn", "cellTools_own_embeddings", f"pearson_rna_weight_vs_vi10k_k{col.split('_k')[1]}",
            pearsonr(wnn.obs.loc[sh, "rna_weight"], vw.loc[sh, col])[0], len(sh))
    add("weights", "wnn", "cellTools_own_embeddings", "mean_rna_weight", wnn.obs["rna_weight"].mean())
    add("weights", "wnn", "vi10k_k15", "mean_rna_weight", vw["rna:w_k15"].mean())
    add("weights", "wnn", "vi10k_k20", "mean_rna_weight", vw["rna:w_k20"].mean())

    # 4. scVI / MultiVI
    models = {"scvi": ("rna", tsv(VI / "scvi_clusters.tsv")["scvi_leiden_r1"]), "multivi": ("wnn", tsv(VI / "multivi_clusters.tsv")["multivi_leiden_r1"])}
    for name, (m, s) in models.items():
        s = pd.Series(s.to_numpy().astype(int).astype(str), index=s.index)
        add("models", m, name, "n_clusters", s.nunique(), len(s))
        r, n = shared_ari(ours[m], s)
        add("models", m, name, "ari_vs_cellTools", r, n)
        r, n = shared_ari(labels(vi[m], f"{m}_leiden_r1_k15"), s)
        add("models", m, name, "ari_vs_vi10k_classical", r, n)
        for who, lab in (("model", s), ("cellTools", ours[m]), ("vi10k_classical", labels(vi[m], f"{m}_leiden_r1_k15"))):
            sh = lab.index.intersection(az.index)
            add("models", m, name, f"ari_vs_azimuth_{who}", ari(az[sh], lab[sh]), len(sh))

    # 5. depth: |r| of the first components with the raw fragment count
    nfr = atac.obs["n_fragments"].to_numpy()
    sp = np.asarray(atac.obsm["X_spectral"])
    for c in range(3):
        ok = np.isfinite(sp[:, c])
        add("depth", "atac", "cellTools_spectral", f"abs_r_comp{c + 1}", abs(pearsonr(sp[ok, c], nfr[ok])[0]))
    dc = pd.read_csv(VI / "atac_lsi_depth_cor.tsv", sep="\t")
    for c in range(3):
        add("depth", "atac", "vi10k_lsi", f"abs_r_comp{c + 1}", abs(dc["cor_nCount_ATAC"].iloc[c]))

    pd.DataFrame(rows, columns=["section", "modality", "setting", "metric", "value", "n"]).to_csv(a.out, sep="\t", index=False)
    print(pd.DataFrame(rows, columns=["section", "modality", "setting", "metric", "value", "n"]).to_string(index=False))
    shutil.rmtree(w, ignore_errors=True)


if __name__ == "__main__":
    main()
