#!/usr/bin/env python
"""What do more subspace iterations in cellSpectral-atac cost and buy, and where would a convergence stop fall?  (spectral_iters.md)

Needs the experimental build of this branch (env CELLSPECTRAL_ITERS, CELLSPECTRAL_TRACE in rust/src/spectral.rs).

    python docs/benchmarks/spectral_iters.py WORKDIR --spectral-bin DIR [--bin-dir DIR] [--data DIR] [--only ds ...]
           [--stages time quality curve stop] [--seeds 0 1 2] [-p 16]

Stages (all rows go to spectral_iters.tsv: dataset, stage, key, seed, metric, value; curves to spectral_iters_curve.tsv):
  time     wall seconds and peak RSS (/usr/bin/time -f '%e %M') at 30/50/100/200/400 iterations, seed 0, two repeats
           interleaved over iteration counts, with the 1-minute load average read before each run.
  quality  per iteration count (30/100/400) and seed: Leiden ARI vs labels, kNN-set overlap (k=15) with seed 0, Leiden ARI vs seed 0.
  curve    one 400-iteration run per seed with CELLSPECTRAL_TRACE: per iteration ang_m = 1 - mean principal-angle cosine of the
           first m block columns to the previous iterate, res_m = relative Ritz-type residual of the first m columns (m = 10, 50).
  snap     runs at 25/50/100/200/400 iterations: kNN overlap of iteration t with t/2 (same seed), with 400, and across seeds
  stop     for each tolerance and metric, the first iteration under it (400 if never), per seed; then the cross-seed kNN overlap
           when every seed stops at its own iteration.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from atac_embedding_diag import brain10k_peaks, knn_sets, leiden_labels, overlap  # noqa: E402
from spectral_n_features import datasets, prepare, read_store  # noqa: E402

ROOT = HERE.parents[1]
ITERS_TIME = [30, 50, 100, 200, 400]
ITERS_Q = [30, 100, 400]
TOLS = [1e-2, 1e-3, 1e-4]
MAXIT = 400


def load():
    return os.getloadavg()[0]


def run_spectral(exe, base, work, tag, seed, iters, threads, trace=False):
    st = work / f"run_{tag}.zarr"
    shutil.rmtree(st, ignore_errors=True)
    shutil.copytree(base, st)
    env = dict(os.environ, CELLSPECTRAL_ITERS=str(iters))
    if trace:
        env["CELLSPECTRAL_TRACE"] = "1"
    ld = load()
    r = subprocess.run(["/usr/bin/time", "-f", "TIME %e %M", str(exe), "-i", str(st), "--seed", str(seed), "-p", str(threads)],
                       capture_output=True, text=True, env=env)
    if r.returncode:
        raise SystemExit(f"cellSpectral-atac failed: {r.stderr[-500:]}")
    m = re.search(r"TIME (\S+) (\S+)\s*$", r.stderr)
    emb = np.asarray(read_store(st).obsm["X_spectral"])
    shutil.rmtree(st)
    shutil.rmtree(work / f"run_{tag}.spectral.tsv", ignore_errors=True)
    return emb, float(m.group(1)), int(m.group(2)) / 1024, ld, r.stderr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work", type=Path)
    ap.add_argument("--spectral-bin", type=Path, required=True)
    ap.add_argument("--bin-dir", type=Path, default=ROOT.parent / "scdeeptools" / "rust" / "target" / "release")
    ap.add_argument("--data", type=Path, default=ROOT.parent / "scdeeptools" / "data")
    ap.add_argument("--only", nargs="*", default=["shareseq_skin", "brain10k_peaks", "archr_High", "shareseq_brain"])
    ap.add_argument("--stages", nargs="*", default=["time", "quality", "curve", "stop"])
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2])
    ap.add_argument("--out", type=Path, default=HERE / "spectral_iters.tsv")
    ap.add_argument("--out-curve", type=Path, default=HERE / "spectral_iters_curve.tsv")
    ap.add_argument("--tols", nargs="*", type=float, default=TOLS)
    ap.add_argument("--append", action="store_true", help="keep rows/curves already in the TSVs (use with --stages stop --tols ...)")
    ap.add_argument("-p", "--threads", type=int, default=16)
    a = ap.parse_args()
    exe = a.spectral_bin / "cellSpectral-atac-rs"
    a.work.mkdir(parents=True, exist_ok=True)
    ds = datasets(a.data)
    pk, az = brain10k_peaks(a.work, a.data, a.bin_dir, a.threads)
    ds["brain10k_peaks"] = (pk, False, az, None)
    rows, curve = [], []
    if a.append:  # extra stop tolerances on curves already measured
        rows = pd.read_csv(a.out, sep="\t").values.tolist()
        curve = pd.read_csv(a.out_curve, sep="\t").values.tolist()
    s0 = a.seeds[0]

    def save():
        pd.DataFrame(rows, columns=["dataset", "stage", "key", "seed", "metric", "value"]).to_csv(a.out, sep="\t", index=False)
        pd.DataFrame(curve, columns=["dataset", "seed", "iter", "m", "ang", "res"]).to_csv(a.out_curve, sep="\t", index=False)

    for name in a.only:
        src, needs_qc, labels, _ = ds[name]
        w = a.work / name
        shutil.rmtree(w, ignore_errors=True)
        w.mkdir(parents=True)
        base = w / "base.zarr"
        prepare(src, base, needs_qc)
        full = read_store(base)
        if "pass_qc" not in full.obs:
            full.obs["pass_qc"] = (full.obs["n_fragments"].to_numpy() >= 1000) & (full.obs["TSS_enrichment"].to_numpy() >= 5)
            shutil.rmtree(base)
            full.write_zarr(str(base))
        gate = full.obs["pass_qc"].to_numpy().astype(bool)
        names = np.asarray(full.obs_names)[gate]
        lab_ok = pd.Index(names).isin(labels.index)
        y, _ = pd.factorize(labels.reindex(names[lab_ok]).to_numpy())
        print(f"[{name}] {gate.sum()} cells, {lab_ok.sum()} labelled", flush=True)
        embs, nns = {}, {}

        def emb_of(seed, iters, trace=False):
            if (seed, iters) not in embs:
                e = run_spectral(exe, base, w, f"{seed}_{iters}", seed, iters, a.threads, trace)[0][gate]
                assert not np.isnan(e).any()
                embs[(seed, iters)] = e
                nns[(seed, iters)] = knn_sets(e)
            return embs[(seed, iters)]

        if "time" in a.stages:
            for rep in (1, 2):
                for it in ITERS_TIME:
                    e, sec, rss, ld, _ = run_spectral(exe, base, w, "t", s0, it, a.threads)
                    for m, v in (("seconds", sec), ("rss_mb", rss), ("load1", ld)):
                        rows.append((name, "time", it, rep, m, v))
                    print(f"[{name}] time iters={it} rep={rep}: {sec}s {rss:.0f}MB load {ld:.1f}", flush=True)
            save()
        if "quality" in a.stages:
            lab = {}
            for it in ITERS_Q:
                for s in a.seeds:
                    e = emb_of(s, it)
                    lab[(s, it)] = leiden_labels(e, names, w, a.bin_dir, s, a.threads)
                    rows.append((name, "quality", it, s, "leiden_ari_labels", adjusted_rand_score(y, lab[(s, it)][lab_ok])))
                    rows.append((name, "quality", it, s, "leiden_clusters", len(set(lab[(s, it)]))))
                for s in a.seeds[1:]:
                    rows.append((name, "quality", it, s, "knn_overlap_vs_seed0", overlap(nns[(s0, it)], nns[(s, it)])))
                    rows.append((name, "quality", it, s, "leiden_ari_vs_seed0", adjusted_rand_score(lab[(s0, it)], lab[(s, it)])))
                print(f"[{name}] quality iters={it} done", flush=True)
            save()
        stops = {}
        if "curve" in a.stages:
            for s in a.seeds:
                err = run_spectral(exe, base, w, f"c{s}", s, MAXIT, a.threads, trace=True)[4]
                for line in err.splitlines():
                    if line.startswith("TRACE"):
                        _, it, m, ang, res = line.split()
                        curve.append((name, s, int(it), int(m), float(ang), float(res)))
                print(f"[{name}] curve seed {s} done", flush=True)
            save()
        if "snap" in a.stages:  # does a data-side rule (kNN self-overlap between iteration t/2 and t) track the seed overlap?
            snaps = [25, 50, 100, 200, 400]
            for s in a.seeds:
                for it, prev in zip(snaps[1:], snaps):
                    rows.append((name, "snap", it, s, "self_overlap_vs_half", overlap(knn_sets(emb_of(s, prev)), knn_sets(emb_of(s, it)))))
                for it in snaps:
                    rows.append((name, "snap", it, s, "self_overlap_vs_400", overlap(knn_sets(emb_of(s, it)), knn_sets(emb_of(s, 400)))))
            for it in snaps:
                for s in a.seeds[1:]:
                    rows.append((name, "snap", it, s, "knn_overlap_vs_seed0", overlap(knn_sets(emb_of(s0, it)), knn_sets(emb_of(s, it)))))
            print(f"[{name}] snap done", flush=True)
            save()
        if "stop" in a.stages:
            c = pd.DataFrame([r for r in curve if r[0] == name], columns=["dataset", "seed", "iter", "m", "ang", "res"])
            for metric in ("ang", "res"):
                for m in (10, 50):
                    for tol in a.tols:
                        st = {}
                        for s in a.seeds:
                            d = c[(c.seed == s) & (c.m == m)].sort_values("iter")
                            below = d[d[metric] < tol]
                            st[s] = int(below["iter"].iloc[0]) if len(below) else MAXIT
                        key = f"{metric}{m}<{tol:g}"
                        for s in a.seeds:
                            rows.append((name, "stop", key, s, "stop_iter", st[s]))
                        for s in a.seeds[1:]:
                            rows.append((name, "stop", key, s, "knn_overlap_vs_seed0",
                                         overlap(knn_sets(emb_of(s0, st[s0])), knn_sets(emb_of(s, st[s])))))
                        print(f"[{name}] stop {key}: {st}", flush=True)
            save()
        shutil.rmtree(w, ignore_errors=True)
    save()


if __name__ == "__main__":
    main()
