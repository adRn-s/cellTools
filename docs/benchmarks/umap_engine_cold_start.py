"""UMAP start-up (Vikunja #52): warm worker or the umapx engine? Cold-start and layout-parity numbers.

Same three datasets and stores as umap_precomputed_knn.py (martzloff chain, brain10k, bmmc; `prep` of that script
builds them under WORK), n_neighbors 15, min_dist 0.5, spread 1, euclidean, all PCs, threads 4 (the studio defaults).

  python docs/benchmarks/umap_engine_cold_start.py layouts --bin-dir DIR [--jobs 6]   # layouts of 3 engines, metrics
  python docs/benchmarks/umap_engine_cold_start.py time    --bin-dir DIR              # sequential, fresh processes
  python docs/benchmarks/umap_engine_cold_start.py report                             # markdown tables from the tsv

DIR holds the `umapx` binary (`cargo build --release --manifest-path ../umapx/Cargo.toml`). Layouts come from the
production functions of cellTools.ui.umap (`_fit_umap_learn`, `_fit_umapx`), so they are what cellStudio draws:
  plain  umap-learn with its own neighbour search, seeds 0..4 (seeded umap-learn is single-threaded)
  pre    umap-learn on the cellNeighbors graph (precomputed_knn), seeds 0..4
  ux     umapx deterministic mode, seeds 0..4 (it always lays out the cellNeighbors graph)
  uxp    umapx parallel mode (no seed), 5 runs
`time` runs the CLI of the phase (`python -m cellTools.ui.umap STORE --out COPY`), as the cellStudio job runner
does, in a fresh process per measurement, and the umap-learn worker twice in one process (a warm worker).
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from umap_precomputed_knn import K, SUB, TMP, knn_idx, labelsets, loadavg, overlap, paths, purity, spawn

HERE = Path(__file__).resolve().parent
TSV = HERE / "umap_engine_cold_start.tsv"
NN, MD, THREADS = 15, 0.5, 4
SEEDS = [f"s{i}" for i in range(5)]
UNSEEDED = [f"u{i}" for i in range(5)]
COLS = ["dataset", "kind", "group", "a", "b", "metric", "value", "load1"]


def layout_dir(work, ds):
    d = Path(work) / "engine_layouts" / ds
    d.mkdir(parents=True, exist_ok=True)
    return d


def umapx_layouts(work, ds, store, key, bin_dir):
    from cellTools.ui import umap as U

    os.environ["CELLTOOLS_BIN_DIR"] = bin_dir
    d = layout_dir(work, ds)
    x = U._read_pca(store, None)
    knn = U.read_knn(store, NN, key)
    for tag, seed in [(f"ux.s{i}", i) for i in range(5)] + [(f"uxp.u{i}", None) for i in range(5)]:
        emb, _, _ = U._fit_umapx(x, n_neighbors=NN, min_dist=MD, spread=1.0, metric="euclidean", seed=seed,
                                 threads=THREADS, knn=knn)
        np.save(d / f"{tag}.npy", emb)


def layouts(a):
    jobs = []
    for ds, (store, key) in paths(a.work).items():
        d = layout_dir(a.work, ds)
        for v in ("plain", "pre"):
            if not (d / f"{v}.s4.npy").is_file():
                jobs.append((ds, store, key, v, d))

    def go(j):
        ds, store, key, v, d = j
        res = spawn(ds, store, key, NN, MD, v, SEEDS, prefix=d / "x")
        for r in SEEDS:
            (d / f"x.{v}.{r}.npy").rename(d / f"{v}.{r}.npy")
        print("layouts done", ds, v, f"{res['wall_s']:.0f}s", flush=True)

    with ThreadPoolExecutor(a.jobs) as ex:
        list(ex.map(go, jobs))
    for ds, (store, key) in paths(a.work).items():
        umapx_layouts(a.work, ds, store, key, a.bin_dir)
        print("umapx layouts done", ds, flush=True)
    write_tsv(metrics(a))
    print("wrote", TSV)


def metrics(a):
    from scipy.spatial import procrustes
    from sklearn.manifold import trustworthiness
    from sklearn.metrics import silhouette_score

    from cellTools.ui import umap as U

    rows = []
    for ds, (store, key) in paths(a.work).items():
        pcs = U._read_pca(store, None)
        sub = np.sort(np.random.default_rng(0).choice(len(pcs), min(SUB, len(pcs)), replace=False))
        labs = labelsets(ds, store)
        pca_nn = knn_idx(pcs)
        d = layout_dir(a.work, ds)
        lay = {f.stem: np.load(f) for f in sorted(d.glob("*.npy")) if not f.name.startswith("x.")}
        nbr = {k: knn_idx(v) for k, v in lay.items()}

        def add(kind, group, x, y, metric, value, ds=ds):
            rows.append([ds, kind, group, x, y, metric, f"{value:.6g}", ""])

        for k, e in lay.items():
            add("layout", "single", k, "", "trustworthiness", trustworthiness(pcs[sub], e[sub], n_neighbors=K))
            add("layout", "single", k, "", "overlap_with_pca_knn", overlap(nbr[k], pca_nn))
            for ln, lab in labs.items():
                add("layout", "single", k, "", f"silhouette_{ln}", silhouette_score(e[sub], lab[sub]))
                add("layout", "single", k, "", f"purity_{ln}", purity(nbr[k], lab))
        for ln, lab in labs.items():
            add("layout", "single", "pca", "", f"silhouette_{ln}", silhouette_score(pcs[sub], lab[sub]))
            add("layout", "single", "pca", "", f"purity_{ln}", purity(pca_nn, lab))
        pairs = {
            "plain s0 vs plain s1..4 (seed baseline)": [("plain.s0", f"plain.s{j}") for j in range(1, 5)],
            "pre s0 vs pre s1..4 (seed baseline)": [("pre.s0", f"pre.s{j}") for j in range(1, 5)],
            "ux s0 vs ux s1..4 (seed baseline)": [("ux.s0", f"ux.s{j}") for j in range(1, 5)],
            "plain s0 vs ux s0..4": [("plain.s0", f"ux.s{j}") for j in range(5)],
            "pre s0 vs ux s0..4": [("pre.s0", f"ux.s{j}") for j in range(5)],
            "plain s_i vs ux s_i (same seed)": [(f"plain.s{j}", f"ux.s{j}") for j in range(5)],
            "pre s_i vs ux s_i (same seed)": [(f"pre.s{j}", f"ux.s{j}") for j in range(5)],
            "uxp u_i vs uxp u_j (parallel runs)": [(f"uxp.u{i}", f"uxp.u{j}") for i in range(5) for j in range(i + 1, 5)],
            "ux s0 vs uxp u0..4": [("ux.s0", f"uxp.u{j}") for j in range(5)],
        }
        for g, ps in pairs.items():
            for x, y in ps:
                add("pair", g, x, y, "overlap", overlap(nbr[x], nbr[y]))
                add("pair", g, x, y, "procrustes", procrustes(lay[x], lay[y])[2])
        print("metrics", ds, flush=True)
    return rows


def write_tsv(rows, mode="w"):
    with open(TSV, mode) as f:
        if mode == "w":
            f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")


def cli_run(ds, store, key, label, extra, out, env):
    cmd = [sys.executable, "-m", "cellTools.ui.umap", str(store), "--out", str(out), "--knn-key", key,
           "--n-neighbors", str(NN), "--min-dist", str(MD), "--seed", "0", "-p", str(THREADS), *extra]
    load1, t = loadavg(), time.perf_counter()
    p = subprocess.run(cmd, check=False, capture_output=True, text=True, env=env)
    wall = time.perf_counter() - t
    if p.returncode:
        raise RuntimeError(f"{ds} {label}: {p.stderr[-1500:]}")
    return wall, json.loads(p.stdout.strip().splitlines()[-1])["seconds"], load1


def timing(a):
    rows, work = [], Path(a.work)
    base_env = dict(os.environ, CELLTOOLS_BIN_DIR=a.bin_dir)
    cfgs = {"umap-learn": ["--engine", "umap-learn"],
            "umap-learn+pre": ["--engine", "umap-learn", "--precomputed-knn"],
            "umapx": ["--engine", "umapx"]}
    for ds, (store, key) in paths(work).items():
        out = work / "time_out" / f"{ds}.zarr"
        out.parent.mkdir(parents=True, exist_ok=True)
        for label, extra in cfgs.items():
            for cache, rep in [("cold", 0)] + [("warm", r) for r in range(3)]:
                env = dict(base_env)
                if cache == "cold":  # an empty numba cache: compile everything, as after an install
                    cd = work / "numba_cold" / f"{ds}_{label}"
                    shutil.rmtree(cd, ignore_errors=True)
                    cd.mkdir(parents=True)
                    env["NUMBA_CACHE_DIR"] = str(cd)
                wall, secs, load1 = cli_run(ds, store, key, label, extra, out, env)
                for metric, v in (("wall_s", wall), ("in_tool_s", secs)):
                    rows.append([ds, "time", f"{label}/{cache}", "proc", rep, metric, f"{v:.4g}", f"{load1:.1f}"])
                print("time", ds, label, cache, rep, f"wall {wall:.1f}s in-tool {secs:.1f}s load1 {load1:.1f}", flush=True)
        shutil.rmtree(out, ignore_errors=True)
        # a warm worker: three fits of the same layout in one process (what a long-lived umap-learn worker does)
        for v in ("plain", "pre"):
            res = spawn(ds, store, key, NN, MD, v, ["s0", "s0", "s0"], env=dict(os.environ))
            for i, r in enumerate(res["runs"]):
                seq = ("first", "second", "third")[i]
                rows.append([ds, "time", f"worker-{v}", seq, "", "fit_s", f"{r['fit_s']:.4g}", f"{res['load1_launch']:.1f}"])
                rows.append([ds, "time", f"worker-{v}", seq, "", "knn_read_s", f"{r['knn_s']:.4g}", f"{res['load1_launch']:.1f}"])
            rows.append([ds, "time", f"worker-{v}", "proc", "", "import_s", f"{res['import_s']:.4g}", f"{res['load1_launch']:.1f}"])
            print("worker", ds, v, [round(r["fit_s"], 1) for r in res["runs"]], flush=True)
    write_tsv(rows, "a")


def report(a):
    import pandas as pd

    t = pd.read_csv(TSV, sep="\t")
    f = lambda s: f"{s.mean():.3f} ({s.min():.3f}-{s.max():.3f})" if len(s) > 1 else f"{s.iloc[0]:.3f}"  # noqa: E731
    for ds in t["dataset"].unique():
        g = t[(t.dataset == ds) & (t.kind != "time")]
        print(f"\n### {ds}\n")
        print("| pair group | 15-NN overlap | Procrustes disparity |\n|---|---|---|")
        for grp, q in g[g.kind == "pair"].groupby("group", sort=False):
            print(f"| {grp} | {f(q[q.metric == 'overlap'].value)} | {f(q[q.metric == 'procrustes'].value)} |")
        s = g[g.kind == "layout"].copy()
        s["eng"] = s.a.str.split(".").str[0]
        mets = [m for m in s.metric.unique()]
        print("\n| engine | " + " | ".join(mets) + " |\n|---|" + "---|" * len(mets))
        for eng, q in s.groupby("eng", sort=False):
            print(f"| {eng} | " + " | ".join(f(q[q.metric == m].value) if (q.metric == m).any() else "" for m in mets) + " |")
    tt = t[t.kind == "time"]
    print("\n### time (seconds, mean over repeats)\n")
    print("| dataset | run | wall (fresh process) | in-tool | n | load1 at launch |\n|---|---|---|---|---|---|")
    for (ds, grp), q in tt[tt.group.str.contains("/")].groupby(["dataset", "group"], sort=False):
        w, i = q[q.metric == "wall_s"].value, q[q.metric == "in_tool_s"].value
        print(f"| {ds} | {grp} | {w.mean():.1f} ({w.min():.1f}-{w.max():.1f}) | {i.mean():.1f} | {len(w)} | {q.load1.mean():.0f} |")
    print("\n| dataset | worker | import | fit 1st | fit 2nd | fit 3rd | knn read | load1 |\n|---|---|---|---|---|---|---|---|")
    for (ds, grp), q in tt[tt.group.str.startswith("worker")].groupby(["dataset", "group"], sort=False):
        v = lambda m, aa: q[(q.metric == m) & (q.a == aa)].value.iloc[0]  # noqa: E731
        print(f"| {ds} | {grp} | {v('import_s', 'proc'):.1f} | {v('fit_s', 'first'):.1f} | {v('fit_s', 'second'):.1f} | "
              f"{v('fit_s', 'third'):.1f} | {v('knn_read_s', 'second'):.2f} | {q.load1.mean():.0f} |")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["layouts", "time", "report"])
    ap.add_argument("--work", default=str(TMP / "umapengine"))
    ap.add_argument("--bin-dir", default=str(TMP / "cargo-target-analysis-umap-engine" / "release"))
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    {"layouts": layouts, "time": timing, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()
