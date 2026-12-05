"""Fixed --n-features 50000 vs auto (and capped auto) for cellSpectral-atac (and cellDoublet-atac average precision).

Usage: python docs/benchmarks/spectral_n_features.py WORKDIR [DATA_DIR] [--bin-dir rust/target/release] [-p 4]
           [--settings 50000 auto "auto,max=100000" ...] [--seeds 0 1 2] [--only archr_Low ...] [--no-doublet]

Each dataset store is copied to WORKDIR (inputs are never touched), cellSpectral-atac-rs runs once per setting, and the
embedding is scored against labels: leave-one-out kNN accuracy (k=15, components 2..) and the adjusted Rand index of
KMeans(k = number of labels) on the labelled cells. cellDoublet-atac-rs is scored by average precision against demuxlet
SNG/DBL on the labelled-doublet datasets. Appends one row per run to WORKDIR/results.tsv.
"""
import argparse
import itertools
import re
import shutil
import subprocess
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import zarr
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, average_precision_score
from sklearn.neighbors import NearestNeighbors

SETTINGS = ["50000", "auto", "auto:0.02", "auto:0.001"]


def slug(setting):
    return re.sub(r"[^A-Za-z0-9.]+", "_", setting)


def read_store(p):
    return ad.read_zarr(zarr.open_group(str(p), mode="r", use_consolidated=False))


def demuxlet(path):
    df = pd.read_csv(path, sep="\t", usecols=["BARCODE", "BEST", "SNG.1ST"], compression="gzip")
    df = df.set_index("BARCODE")
    kind = df["BEST"].str[:3]
    return kind, df["SNG.1ST"].where(kind == "SNG")


def datasets(D):
    """name -> (store, prepare-with-counts?, cluster labels or None, doublet kind or None)."""
    out = {}
    for lib in ("Low", "High"):
        kind, line = demuxlet(D / f"archr_celllines/GSE162690_demuxlet_CellLine{lib}_mergedBAMs.best.txt.gz")
        out[f"archr_{lib}"] = (D / f"doublet_validation/archr/{lib}.counts.zarr", True, line.dropna(), kind)
    kind, donor = demuxlet(D / "haec_multiome/lane3/GSM7120593_CR74-75_1.demuxlet.concat.best.gz")
    out["haec_lane3"] = (D / "doublet_validation/haec/atac_counts.zarr", True, None, kind)
    ct = pd.read_csv(D / "shareseq/raw/GSM4156599_brain_celltype.txt.gz", sep="\t")
    # the tile store carries the ATAC barcodes in the form of the matrix files; the celltype table lists both forms
    key = ct.set_index("rna.bc")["celltype"]
    out["shareseq_brain"] = (D / "shareseq/zarr/brain.zarr", True, key, None)
    az = pd.read_csv(D / "brain10k/extracted/cell_types/Azimuth/cell_types.csv").set_index("barcode")["broad_cell_type"]
    out["brain10k"] = (D / "brain10k_work/wg_tiles.zarr", False, az, None)
    # second peak matrix: SHARE-seq skin (34k cells, 345k peaks, 23 cell types)
    sk = pd.read_csv(D / "shareseq/raw/GSM4156597_skin_celltype.txt.gz", sep="\t").set_index("rna.bc")["celltype"]
    out["shareseq_skin"] = (D / "shareseq/zarr/skin.zarr", True, sk, None)
    return out


def prepare(src, dst, needs_qc):
    if dst.exists():
        shutil.rmtree(dst)
    if not needs_qc:
        shutil.copytree(src, dst)
        return
    a = read_store(src)
    # no TSS data in the count stores: gate on the counts only, like cellQC-atac's default --min-fragments 1000
    a.obs["pass_qc"] = np.asarray(a.X.sum(axis=1)).ravel() >= 1000
    a.write_zarr(str(dst))


def embedding_quality(path, labels):
    a = read_store(path)
    emb = np.asarray(a.obsm["X_spectral"])
    names = pd.Index(a.obs_names)
    ok = ~np.isnan(emb).any(axis=1) & names.isin(labels.index)
    x = emb[ok][:, 1:]
    y = labels.reindex(names[ok]).to_numpy()
    nn = NearestNeighbors(n_neighbors=16).fit(x)
    idx = nn.kneighbors(x, return_distance=False)[:, 1:]
    codes, uniq = pd.factorize(y)
    pred = np.array([np.bincount(codes[r]).argmax() for r in idx])
    acc = float((pred == codes).mean())
    km = KMeans(n_clusters=len(uniq), n_init=5, random_state=0).fit(x)
    return acc, float(adjusted_rand_score(codes, km.labels_)), int(ok.sum()), len(uniq)


def run(cmd):
    t = time.perf_counter()
    r = subprocess.run(cmd, capture_output=True, text=True)
    return time.perf_counter() - t, r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir")
    ap.add_argument("data_dir", nargs="?", default="data")
    ap.add_argument("--bin-dir", default="rust/target/release")
    ap.add_argument("-p", "--threads", default="4")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--settings", nargs="*", default=SETTINGS, help="--n-features values, e.g. 50000 auto auto:0.02 auto,max=100000")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0], help="--seed of cellSpectral and cellDoublet-atac")
    ap.add_argument("--no-doublet", action="store_true")
    a = ap.parse_args()
    W = Path(a.workdir)
    W.mkdir(parents=True, exist_ok=True)
    D = Path(a.data_dir).resolve()
    B = Path(a.bin_dir).resolve()
    res = W / "results.tsv"
    if not res.exists():
        res.write_text("dataset\tseed\ttool\tn_features_arg\tn_features_chosen\tcells_kept\tseconds\tknn_acc\tari\tn_labelled\tn_labels\tdoublet_ap\tn_scored\n")
    for name, (src, needs_qc, labels, kind) in datasets(D).items():
        if a.only and name not in a.only:
            continue
        for seed, s in itertools.product(a.seeds, a.settings):
            st = W / f"{name}.{slug(s)}.s{seed}.zarr"
            prepare(src, st, needs_qc)
            sec, r = run([str(B / "cellSpectral-atac-rs"), "-i", str(st), "--n-features", s, "--seed", str(seed), "-p", a.threads])
            if r.returncode:
                print(name, s, "FAILED", r.stderr[-300:])
                continue
            kept = int(re.search(r"(\d+) of \d+ cells pass QC, (\d+) features", r.stderr).group(1))
            nfeat = int(re.search(r"cells pass QC, (\d+) features", r.stderr).group(1))
            acc = ari = nl = nlab = float("nan")
            if labels is not None:
                acc, ari, nl, nlab = embedding_quality(st, labels)
            row = [name, seed, "cellSpectral", s, nfeat, kept, f"{sec:.1f}", f"{acc:.4f}", f"{ari:.4f}", nl, nlab, "", ""]
            with open(res, "a") as f:
                f.write("\t".join(map(str, row)) + "\n")
            print(*row, flush=True)
            shutil.rmtree(st)
            Path(str(st).replace(".zarr", ".spectral.tsv")).unlink(missing_ok=True)
        if kind is None or a.no_doublet:
            continue
        for seed, s in itertools.product(a.seeds, a.settings):
            out = W / f"{name}.dbl.{slug(s)}.s{seed}.zarr"
            if out.exists():
                shutil.rmtree(out)
            sec, r = run([str(B / "cellDoublet-atac-rs"), "-i", str(src), "-o", str(out), "--n-features", s, "--seed", str(seed), "-p", a.threads])
            if r.returncode:
                print(name, s, "DBL FAILED", r.stderr[-300:])
                continue
            m = re.search(r"(\d+) features(?: detected|, the ceiling)", r.stderr)
            nfeat = m.group(1) if m else s
            sc = pd.read_csv(str(out).replace(".zarr", ".doublet_scores.tsv"), sep="\t").set_index("barcode")["doublet_score"]
            lab = kind.reindex(sc.index)
            m = sc.notna() & lab.isin(["SNG", "DBL"])
            ap_ = average_precision_score(lab[m] == "DBL", sc[m])
            row = [name, seed, "cellDoublet-atac", s, nfeat, int(sc.notna().sum()), f"{sec:.1f}", "", "", "", "", f"{ap_:.4f}", int(m.sum())]
            with open(res, "a") as f:
                f.write("\t".join(map(str, row)) + "\n")
            print(*row, flush=True)
            for pth in W.glob(f"{name}.dbl.{slug(s)}.s{seed}*"):
                shutil.rmtree(pth) if pth.is_dir() else pth.unlink()


if __name__ == "__main__":
    main()
