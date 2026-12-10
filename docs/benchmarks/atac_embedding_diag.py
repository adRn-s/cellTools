#!/usr/bin/env python
"""Diagnosis: cellSpectral-atac (cosine spectral) against TF-IDF + LSI, on every labelled ATAC count matrix, several seeds.

No Rust change: LSI is computed here in Python (Signac method 1 TF-IDF, randomized truncated SVD, no centring) so the question
"is the spectral embedding worse, different, or just noisier?" can be answered before any code is written.

Embeddings per dataset and seed (cells passing the cellQC-atac-style gate only):
  spectral          cellSpectral-atac output as written (all components)
  spectral_2_30     spectral without the first component, at most 29 left (dimension parity with LSI 2:30)
  lsi               TF-IDF + SVD 50, components 2:30, features detected in >= 5 cells
  lsi_top50k        same, but only the 50000 most detected features (the spectral default feature count)
  lsi_c1            same as lsi but keeps component 1 (1:30): shows what the depth component does
Metrics vs the dataset labels, on labelled cells: kNN accuracy (k=15, leave-one-out), ARI of KMeans(k = n labels), ARI of Leiden
(cellNeighbors -k 15 + cellCluster, resolution 1, one restart, seed = embedding seed), silhouette of the labels, depth correlation
(|Pearson r| of components 1 to 3 with log1p fragment count). Also kNN-set overlap (k=15) between embeddings and between seeds
of one embedding (the noise floor of the overlap).

    python docs/benchmarks/atac_embedding_diag.py WORKDIR [DATA_DIR] [--bin-dir DIR] [--seeds 0 1 2 3 4] [--only archr_Low ...] [-p 16]

Output: atac_embedding_diag.tsv (long: dataset, embedding, seed, metric, value) next to this script.
"""
import argparse
import shutil
import subprocess
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import zarr
from sklearn.cluster import KMeans
from sklearn.decomposition import TruncatedSVD
from sklearn.metrics import adjusted_rand_score, silhouette_score
from sklearn.neighbors import NearestNeighbors

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from spectral_n_features import datasets, prepare, read_store  # noqa: E402

ROOT = HERE.parents[1]
K = 15


def tfidf_signac(x):
    """Signac TF-IDF method 1: log1p(1e4 * x / cell_total * n_cells / feature_total)."""
    x = sp.csr_matrix(x, dtype=np.float32)
    row = np.asarray(x.sum(1)).ravel()
    col = np.asarray(x.sum(0)).ravel()
    tf = sp.diags(1.0 / np.maximum(row, 1)) @ x
    out = tf @ sp.diags(x.shape[0] / np.maximum(col, 1))
    out.data = np.log1p(out.data * 1e4)
    return out


def lsi(x, features, seed, n=50):
    t = tfidf_signac(x[:, features])
    return TruncatedSVD(n_components=n, algorithm="randomized", n_iter=5, random_state=seed).fit_transform(t)


def knn_sets(emb):
    idx = NearestNeighbors(n_neighbors=K + 1).fit(emb).kneighbors(emb, return_distance=False)[:, 1:]
    return idx


def overlap(a, b):
    """Mean over cells of |kNN_a and kNN_b| / K, rows aligned."""
    return float(np.mean([len(set(x) & set(y)) / K for x, y in zip(a, b)]))


def label_metrics(emb, y_codes, n_lab, idx):
    pred = np.array([np.bincount(y_codes[r]).argmax() for r in idx])
    km = KMeans(n_clusters=n_lab, n_init=5, random_state=0).fit(emb)
    sil = silhouette_score(emb, y_codes, sample_size=min(len(y_codes), 10000), random_state=0)
    return {"knn_acc": float((pred == y_codes).mean()), "kmeans_ari": float(adjusted_rand_score(y_codes, km.labels_)),
            "silhouette": float(sil)}


def leiden_labels(emb, names, work, bins, seed, threads):
    st = work / f"leiden_{seed}.zarr"
    shutil.rmtree(st, ignore_errors=True)
    a = ad.AnnData(obs=pd.DataFrame(index=pd.Index(list(names), dtype=str)))
    a.obsm["X_emb"] = np.asarray(emb, dtype=np.float64)
    a.write_zarr(st)
    for cmd in ([bins / "cellNeighbors-rs", "-i", st, "--use-rep", "X_emb", "-k", K, "-p", threads],
                [bins / "cellCluster-rs", "-i", st, "--seed", seed, "--restarts", 1, "--min-cluster-size", 0,
                 "--resolution", 1, "-p", threads]):
        r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, check=False)
        if r.returncode:
            raise SystemExit(f"{cmd[0].name} failed: {r.stderr[-500:]}")
    obs = ad.read_zarr(zarr.open_group(str(st), mode="r", use_consolidated=False)).obs
    return obs["leiden"].astype(str).to_numpy()


def brain10k_peaks(work, data, bins, threads):
    """Peak matrix of the 10x brain 10k (the Cell Ranger peaks), same cells as the tutorial, with the cellQC-atac gate."""
    import h5py
    d = data / "brain10k"
    pfx = d / "10k_Human_Brain_MO_gemx_"
    st = work / "brain10k_peaks.zarr"
    if not st.exists():
        bc = work / "gex_barcodes.txt"
        with h5py.File(f"{pfx}filtered_feature_bc_matrix.h5", "r") as f:
            bc.write_text("".join(b.decode() + "\n" for b in f["matrix/barcodes"][:]))
        run = lambda *c: subprocess.run([str(x) for x in c], check=True, capture_output=True)  # noqa: E731
        run(bins / "cellCountMatrix-atac-rs", "-i", f"{pfx}atac_fragments.tsv.gz", "-o", st, "--chrom-sizes",
            d / "reference" / "GRCh38.chrom.sizes", "--peaks", f"{pfx}atac_peaks.bed", "--barcodes", bc, "-p", threads)
        tsv = work / "brain10k_qc.tsv"
        run(bins / "cellQC-atac-rs", "-f", f"{pfx}atac_fragments.tsv.gz", "-o", tsv, "--peaks", f"{pfx}atac_peaks.bed",
            "--tss", d / "reference" / "gencode.v50.primary_assembly.annotation.gtf.gz", "--barcodes", bc, "-p", threads)
        a = read_store(st)
        qc = pd.read_csv(tsv, sep="\t", index_col="barcode").reindex(a.obs_names)
        a.obs["pass_qc"] = qc["pass_qc"].fillna(False).astype(bool).to_numpy()
        shutil.rmtree(st)
        a.write_zarr(str(st))
    az = pd.read_csv(d / "extracted/cell_types/Azimuth/cell_types.csv").set_index("barcode")["broad_cell_type"]
    return st, az


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work", type=Path)
    ap.add_argument("data", type=Path, nargs="?", default=ROOT.parent / "scdeeptools" / "data")
    ap.add_argument("--bin-dir", type=Path, default=ROOT.parent / "scdeeptools" / "rust" / "target" / "release")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--only", nargs="*")
    ap.add_argument("-p", "--threads", type=int, default=16)
    ap.add_argument("--out", type=Path, default=HERE / "atac_embedding_diag.tsv")
    a = ap.parse_args()
    a.work.mkdir(parents=True, exist_ok=True)
    ds = datasets(a.data)
    ds = {k: v for k, v in ds.items() if k in ("archr_Low", "archr_High", "shareseq_brain", "shareseq_skin", "brain10k")}
    pk, az = brain10k_peaks(a.work, a.data, a.bin_dir, a.threads)
    ds["brain10k_peaks"] = (pk, False, az, None)
    rows = []

    def add(name, emb, seed, metric, v):
        rows.append((name, emb, seed, metric, v))

    for name, (src, needs_qc, labels, _kind) in ds.items():
        if a.only and name not in a.only:
            continue
        t0 = time.time()
        w = a.work / name
        shutil.rmtree(w, ignore_errors=True)
        w.mkdir(parents=True)
        base = w / "base.zarr"
        prepare(src, base, needs_qc)
        full = read_store(base)
        if "pass_qc" in full.obs:
            gate = full.obs["pass_qc"].to_numpy().astype(bool)
        else:  # stores from before cellQC-atac wrote the gate: same defaults (1000 fragments, TSS enrichment 5)
            gate = (full.obs["n_fragments"].to_numpy() >= 1000) & (full.obs["TSS_enrichment"].to_numpy() >= 5)
            full.obs["pass_qc"] = gate
            shutil.rmtree(base)
            full.write_zarr(str(base))
        names = np.asarray(full.obs_names)[gate]
        x = sp.csr_matrix(full.X)[np.flatnonzero(gate)]
        depth = np.log1p(np.asarray(x.sum(1)).ravel())
        det = np.asarray((x > 0).sum(0)).ravel()
        feats_all = np.flatnonzero(det >= 5)
        feats_top = np.argsort(-det)[:50000]
        lab_ok = pd.Index(names).isin(labels.index)
        y_codes, uniq = pd.factorize(labels.reindex(names[lab_ok]).to_numpy())
        print(f"[{name}] {len(names)} cells pass, {lab_ok.sum()} labelled, {len(uniq)} labels, {x.shape[1]} features", flush=True)

        embs = {}
        for s in a.seeds:
            st = w / f"spectral_{s}.zarr"
            shutil.copytree(base, st)
            r = subprocess.run([str(a.bin_dir / "cellSpectral-atac-rs"), "-i", str(st), "--seed", str(s), "-p", str(a.threads)],
                               capture_output=True, text=True, check=False)
            if r.returncode:
                raise SystemExit(f"cellSpectral-atac failed on {name}: {r.stderr[-500:]}")
            sp_full = np.asarray(read_store(st).obsm["X_spectral"])[gate]
            keep = ~np.isnan(sp_full).any(1)
            assert keep.all(), "spectral NaN rows among gated cells"
            embs[("spectral", s)] = sp_full
            embs[("spectral_2_30", s)] = sp_full[:, 1:30]
            l_all = lsi(x, feats_all, s)
            embs[("lsi", s)] = l_all[:, 1:30]
            embs[("lsi_c1", s)] = l_all[:, :30]
            embs[("lsi_top50k", s)] = lsi(x, feats_top, s)[:, 1:30]
            print(f"[{name}] seed {s} embeddings done ({time.time() - t0:.0f}s)", flush=True)

        knn = {}
        for (e, s), emb in embs.items():
            e_l = emb[lab_ok]
            idx_l = knn_sets(e_l)
            for m, v in label_metrics(e_l, y_codes, len(uniq), idx_l).items():
                add(name, e, s, m, v)
            lab = leiden_labels(emb, names, w, a.bin_dir, s, a.threads)
            add(name, e, s, "leiden_ari", adjusted_rand_score(y_codes, lab[lab_ok]))
            add(name, e, s, "leiden_clusters", len(set(lab)))
            for c in range(3):
                add(name, e, s, f"depth_abs_r_comp{c + 1}", abs(float(np.corrcoef(emb[:, c], depth)[0, 1])))
            knn[(e, s)] = knn_sets(emb)
        s0 = a.seeds[0]
        for e in ("spectral", "lsi", "lsi_top50k"):
            for s in a.seeds[1:]:
                add(name, e, s, "knn_overlap_vs_seed0", overlap(knn[(e, s0)], knn[(e, s)]))
        for e in ("spectral_2_30", "lsi", "lsi_c1", "lsi_top50k"):
            add(name, e, s0, "knn_overlap_vs_spectral", overlap(knn[("spectral", s0)], knn[(e, s0)]))
        add(name, "lsi_top50k", s0, "knn_overlap_vs_lsi", overlap(knn[("lsi", s0)], knn[("lsi_top50k", s0)]))
        pd.DataFrame(rows, columns=["dataset", "embedding", "seed", "metric", "value"]).to_csv(a.out, sep="\t", index=False)
        print(f"[{name}] done in {time.time() - t0:.0f}s", flush=True)
        shutil.rmtree(w, ignore_errors=True)


if __name__ == "__main__":
    main()
