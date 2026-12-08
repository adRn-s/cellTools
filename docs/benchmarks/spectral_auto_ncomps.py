#!/usr/bin/env python
"""Would an automatic number of components for cellSpectral-atac be stable and keep label information?

No Rust change. Runs the existing cellSpectral-atac (50 components, --seed 0-4) on the six labelled ATAC sets of
atac_embedding_diag.py, ports rust/src/npcs.rs (elbow, asymptote, with_floor, ensemble_sizes) to Python, applies the rules to
the eigenvalue curve of every seed, then scores the first k columns of X_spectral for every candidate k.

How the rules are applied (spectral eigenvalues are not PCA variance ratios; eigenvalue 1 is the trivial/depth axis):
  all   var_ratio = ev / sum(ev) over the 50 components (the depth axis included, it towers over the rest)
  nd    var_ratio = ev[1:] / sum(ev[1:]) (depth axis left out of the curve); k = rule + 1 so that the depth column is kept
  *_sv  same but the eigenvalue is read as a singular value (var_ratio = ev**2 / sum), a flatter-looking curve
Rules: elbow, asym (tau 0.1), asym05 / asym20 (tau 0.05 / 0.2), ens = asym k, 2k, 4k. with_floor (min 3) applied to all.
The embedding used for a rule is the first k columns, k = the median over the 5 seeds of the k that seed's curve gave.

Per dataset, per candidate k, per seed: kNN accuracy (k=15, leave-one-out majority), KMeans ARI, silhouette, Leiden ARI
(cellNeighbors + cellCluster, one restart), recall / F1 of the 3 smallest labels (kNN majority vote), and the k=15 kNN-set
overlap with seed 0 (the noise floor across seeds). One run per setting.

    python docs/benchmarks/spectral_auto_ncomps.py WORKDIR [DATA_DIR] [--bin-dir DIR] [--only NAME ...] [-p 16]

Output: spectral_auto_ncomps_k.tsv (dataset, seed, rule, k) and spectral_auto_ncomps.tsv (dataset, k, seed, metric, value).
"""
import argparse
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import f1_score, recall_score, adjusted_rand_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from atac_embedding_diag import (brain10k_peaks, datasets, knn_sets, label_metrics, leiden_labels,  # noqa: E402
                                 overlap, prepare, read_store)

ROOT = HERE.parents[1]
FLOOR = 3


# ---- faithful port of rust/src/npcs.rs -------------------------------------------------------------------------------
def elbow(v):
    k = len(v)
    if k < 3:
        return k
    y = np.sqrt(np.maximum(np.asarray(v, float), 0.0))
    hi, lo = y[0], y[-1]
    if not hi > lo:
        return 1
    best_i, best_d = 0, -np.inf
    for i, yi in enumerate(y):
        d = (1.0 - i / (k - 1)) - (yi - lo) / (hi - lo)
        if d > best_d + 1e-12:
            best_i, best_d = i, d
    return max(best_i, 1)


def asymptote(v, tau=0.1):
    k = len(v)
    if k < 3:
        return k
    y = np.sqrt(np.maximum(np.asarray(v, float), 0.0))
    tail = np.sort(y[k - -(-k // 4):])
    floor = tail[len(tail) // 2]
    top = y[1] if (y[0] > 2.0 * y[1] and y[1] > floor) else y[0]
    height = top - floor
    if not height > 0.0:
        return 1
    hit = np.flatnonzero(y - floor <= tau * height)
    return max(int(hit[0]) if len(hit) else k, 1)


def with_floor(k, fitted):
    return max(k, min(FLOOR, fitted))


def ensemble_sizes(k, fitted):
    out = []
    for m in (k, 2 * k, 4 * k):
        m = min(m, fitted)
        if not out or out[-1] != m:
            out.append(m)
    return out


# ---- rules on one eigenvalue curve --------------------------------------------------------------------------------------
def rule_ks(ev):
    """{rule name: k (columns of X_spectral)} for one seed's 50 eigenvalues."""
    n = len(ev)
    out = {}
    for sv in (False, True):
        for nd in (False, True):
            e = np.asarray(ev[1:] if nd else ev, float)
            vr = (e ** 2 if sv else e)
            vr = vr / vr.sum()
            sfx = ("_nd" if nd else "_all") + ("_sv" if sv else "")
            add = 1 if nd else 0
            for nm, k in (("elbow", elbow(vr)), ("asym", asymptote(vr, 0.1)), ("asym05", asymptote(vr, 0.05)),
                          ("asym20", asymptote(vr, 0.2))):
                out[nm + sfx] = min(with_floor(k, len(vr)) + add, n)
    return out


def per_label(y, pred, small):
    rec = recall_score(y, pred, labels=small, average=None, zero_division=0)
    f1 = f1_score(y, pred, labels=small, average=None, zero_division=0)
    return rec, f1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work", type=Path)
    ap.add_argument("data", type=Path, nargs="?", default=ROOT.parent / "scdeeptools" / "data")
    ap.add_argument("--bin-dir", type=Path, default=ROOT.parent / "scdeeptools" / "rust" / "target" / "release")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--only", nargs="*")
    ap.add_argument("-p", "--threads", type=int, default=16)
    a = ap.parse_args()
    a.work.mkdir(parents=True, exist_ok=True)
    ds = {k: v for k, v in datasets(a.data).items()
          if k in ("archr_Low", "archr_High", "shareseq_brain", "shareseq_skin", "brain10k")}
    pk, az = brain10k_peaks(a.work, a.data, a.bin_dir, a.threads)
    ds["brain10k_peaks"] = (pk, False, az, None)
    krows, mrows = [], []
    for name, (src, needs_qc, labels, _kind) in ds.items():
        if a.only and name not in a.only:
            continue
        w = a.work / name
        shutil.rmtree(w, ignore_errors=True)
        w.mkdir(parents=True)
        base = w / "base.zarr"
        prepare(src, base, needs_qc)
        full = read_store(base)
        if "pass_qc" in full.obs:
            gate = full.obs["pass_qc"].to_numpy().astype(bool)
        else:
            gate = (full.obs["n_fragments"].to_numpy() >= 1000) & (full.obs["TSS_enrichment"].to_numpy() >= 5)
            full.obs["pass_qc"] = gate
            shutil.rmtree(base)
            full.write_zarr(str(base))
        names = np.asarray(full.obs_names)[gate]
        lab_ok = pd.Index(names).isin(labels.index)
        y, uniq = pd.factorize(labels.reindex(names[lab_ok]).to_numpy())
        counts = np.bincount(y)
        small = list(np.argsort(counts)[:3]) if len(uniq) >= 6 else []
        print(f"[{name}] {len(names)} cells, {lab_ok.sum()} labelled, {len(uniq)} labels; smallest "
              f"{[(str(uniq[i]), int(counts[i])) for i in small]}", flush=True)
        embs, evs = {}, {}
        for s in a.seeds:
            st = w / f"spectral_{s}.zarr"
            shutil.copytree(base, st)
            r = subprocess.run([str(a.bin_dir / "cellSpectral-atac-rs"), "-i", str(st), "--seed", str(s), "-p",
                                str(a.threads)], capture_output=True, text=True)
            if r.returncode:
                raise SystemExit(f"cellSpectral-atac failed on {name}: {r.stderr[-500:]}")
            embs[s] = np.asarray(read_store(st).obsm["X_spectral"])[gate]
            tsv = next(w.glob(f"spectral_{s}*.spectral.tsv"))
            evs[s] = pd.read_csv(tsv, sep="\t")["eigenvalue"].to_numpy()
            for rn, k in rule_ks(evs[s]).items():
                krows.append((name, s, rn, k))
        kdf = pd.DataFrame([r for r in krows if r[0] == name], columns=["dataset", "seed", "rule", "k"])
        med = kdf.groupby("rule")["k"].median().round().astype(int)
        cand = {"fixed10": 10, "fixed20": 20, "fixed30": 30, "fixed50": 50}
        for rn in ("elbow_all", "elbow_nd", "asym_all", "asym_nd", "asym05_nd", "asym20_nd"):
            cand[rn] = int(med[rn])
        base_k = int(med["asym_nd"]) - 1
        for i, m in enumerate(ensemble_sizes(base_k, 49)[1:], start=1):
            cand[f"ens_nd_{2 ** i}k"] = m + 1
        for i, m in enumerate(ensemble_sizes(int(med["asym_all"]), 50)[1:], start=1):
            cand[f"ens_all_{2 ** i}k"] = m
        for rn, k in cand.items():
            krows.append((name, -1, "median:" + rn, k))
        ks = sorted(set(cand.values()))
        print(f"[{name}] candidate k {ks}; median rule k: {dict(cand)}", flush=True)
        knn0 = None
        for k in ks:
            knn = {}
            for s in a.seeds:
                e = embs[s][:, :k]
                el = e[lab_ok]
                idx = knn_sets(el)
                for m, v in label_metrics(el, y, len(uniq), idx).items():
                    mrows.append((name, k, s, m, v))
                lab = leiden_labels(e, names, w, a.bin_dir, s, a.threads)
                mrows.append((name, k, s, "leiden_ari", adjusted_rand_score(y, lab[lab_ok])))
                mrows.append((name, k, s, "leiden_clusters", len(set(lab))))
                pred = np.array([np.bincount(y[r]).argmax() for r in idx])
                if small:
                    rec, f1 = per_label(y, pred, small)
                    for j, li in enumerate(small):
                        mrows.append((name, k, s, f"recall_small{j + 1}", rec[j]))
                        mrows.append((name, k, s, f"f1_small{j + 1}", f1[j]))
                knn[s] = knn_sets(e)
            for s in a.seeds[1:]:
                mrows.append((name, k, s, "knn_overlap_vs_seed0", overlap(knn[a.seeds[0]], knn[s])))
            print(f"[{name}] k={k} done", flush=True)
        pd.DataFrame(krows, columns=["dataset", "seed", "rule", "k"]).to_csv(HERE / "spectral_auto_ncomps_k.tsv", sep="\t",
                                                                           index=False)
        pd.DataFrame(mrows, columns=["dataset", "k", "seed", "metric", "value"]).to_csv(HERE / "spectral_auto_ncomps.tsv",
                                                                                      sep="\t", index=False)
        pd.DataFrame({"label": uniq, "n": counts}).to_csv(HERE / f"spectral_auto_ncomps_labels_{name}.tsv", sep="\t",
                                                          index=False)
        shutil.rmtree(w, ignore_errors=True)


if __name__ == "__main__":
    main()
