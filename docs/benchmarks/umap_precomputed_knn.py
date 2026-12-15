"""Is `umap.precomputed_knn` (umap-learn fed the exact cellNeighbors graph) a legitimate speed-up? Numbers.

Datasets (read in place; derived stores go to WORK, default $TMPDIR/umappk, and are deleted afterwards):
  martzloff  the real cellStudio chain (qc -> features -> graph -> cluster, defaults, mt_prefix 'mt-'), graph key
             'neighbors', labels = the Leiden clusters of that chain
  brain10k   10x GEM-X Multiome human brain, RNA (10,043 cells), graph key 'ct15', labels = Leiden and Azimuth
  bmmc       NeurIPS 2021 BMMC, 19,999 random cells, graph key 'ct15', labels = Leiden and cell_type
brain10k and bmmc stores come from umap_rs_eval_prep.py (cellRNA --n-hvg 2000 --n-pcs 50, cellNeighbors -k 15).
Every variant uses all PCs of obsm/X_pca, the columns the graph was built on, so the exact graph and umap-learn's own
search see the same space.

  python docs/benchmarks/umap_precomputed_knn.py prep    [--bin-dir DIR] [--work WORK]   # build the three stores
  python docs/benchmarks/umap_precomputed_knn.py layouts [--jobs 6]                        # all layouts, then metrics
  python docs/benchmarks/umap_precomputed_knn.py time                                      # sequential, nothing else of ours running
  python docs/benchmarks/umap_precomputed_knn.py report                                    # markdown tables from the tsv

`layouts` writes umap_precomputed_knn.tsv (kind layout/pair), `time` appends kind=time rows. The layout workers run
concurrently, so their own times are NOT reported; the timings come from `time` only. The worker calls the production
functions of cellTools.ui.umap (_read_pca, read_knn, _fit_umap_learn), so the layouts are what cellStudio would draw.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TSV = HERE / "umap_precomputed_knn.tsv"
DATA = Path.home() / "bioinfo" / "scdeeptools" / "data"
H5 = DATA / "martzloff/resources/raw_data/counts_EU056361/SCF-GFP_mouse_digest_cells/outs/filtered_feature_bc_matrix.h5"
TMP = Path(os.environ.get("TMPDIR", "/tmp"))
SETTINGS = [(15, 0.5), (12, 0.4)]  # (n_neighbors, min_dist): the studio default and the old Seurat setting
SEEDED = [f"s{i}" for i in range(5)]
UNSEEDED = [f"u{i}" for i in range(5)]
VARIANTS = ("plain", "pre")
THREADS = 4  # threads of the unseeded runs (the cellStudio default)
SUB = 5000  # cells of the subsample for trustworthiness and silhouette
K = 15  # neighbours of the 2-D overlap / purity / trustworthiness
COLS = ["dataset", "n_neighbors", "min_dist", "kind", "group", "a", "b", "metric", "value", "load1"]


def loadavg():
    return float(Path("/proc/loadavg").read_text().split()[0])


def paths(work):
    w = Path(work)
    return {"martzloff": (w / "martzloff_chain" / "05_cluster.zarr", "neighbors"),
            "brain10k": (w / "stores" / "brain10k.zarr", "ct15"),
            "bmmc": (w / "stores" / "bmmc.zarr", "ct15")}


# ---- prep ----------------------------------------------------------------------------------------
def prep(a):
    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, CELLTOOLS_BIN_DIR=a.bin_dir)
    subprocess.run([sys.executable, str(HERE / "umap_rs_eval_prep.py"), str(work / "stores"), "--bin-dir", a.bin_dir,
                    "-p", "16", "--only", "brain10k", "bmmc"], check=True, env=env)
    from fastapi.testclient import TestClient

    from cellTools.ui.server import create_app
    from cellTools.ui.server.jobs import JobRunner, tool_env
    from cellTools.workflow import Workflow

    wf = Workflow()
    wf.settings.input, wf.settings.outdir, wf.settings.threads = str(H5), str(work / "martzloff_chain"), 16
    e = tool_env()
    e["CELLTOOLS_BIN_DIR"] = a.bin_dir
    c = TestClient(create_app(wf, runner=JobRunner(env=e)))
    assert c.put("/api/workflow/params", json=dict(phase="qc", values=dict(mt_prefix="mt-"))).status_code == 200
    for phase in ("qc", "features", "graph", "cluster"):
        r = c.post(f"/api/phases/{phase}/run")
        assert r.status_code == 200, r.text
        while (info := c.get(f"/api/jobs/{r.json()['id']}").json())["state"] not in ("done", "failed", "cancelled"):
            time.sleep(0.2)
        assert info["state"] == "done", (phase, info)
        if phase != "cluster":
            assert c.post(f"/api/phases/{phase}/lock").status_code == 200
    print("prep done", work)


# ---- worker: one process, several fits ------------------------------------------------------------
def worker(a):
    """Fit the runs of `--runs` (s<seed> = seeded, u = unseeded, threads) in this process, in order.
    The first fit is the fresh-process fit (numba compiles), the following ones are warm."""
    t_proc = time.perf_counter()
    load_start = loadavg()
    t = time.perf_counter()
    import umap  # noqa: F401

    from cellTools.ui import umap as U

    import_s = time.perf_counter() - t
    t = time.perf_counter()
    x = U._read_pca(a.store, None)
    load_s = time.perf_counter() - t
    runs = []
    for name in a.runs:
        seed = int(name[1:]) if name.startswith("s") else None
        t = time.perf_counter()
        knn = U.read_knn(a.store, a.n_neighbors, a.key) if a.variant == "pre" else None
        knn_s = time.perf_counter() - t
        t = time.perf_counter()
        emb, n_jobs, _ = U._fit_umap_learn(x, n_neighbors=a.n_neighbors, min_dist=a.min_dist, spread=1.0,
                                           metric="euclidean", seed=seed, threads=THREADS, knn=knn)
        fit_s = time.perf_counter() - t
        runs.append(dict(name=name, knn_s=knn_s, fit_s=fit_s, n_jobs=n_jobs))
        if a.prefix:
            np.save(f"{a.prefix}.{a.variant}.{name}.npy", emb)
    print(json.dumps(dict(import_s=import_s, load_s=load_s, runs=runs, load1_start=load_start,
                          worker_s=time.perf_counter() - t_proc)))


def spawn(ds, store, key, nn, md, variant, runs, prefix=None, env=None):
    cmd = [sys.executable, str(Path(__file__).resolve()), "worker", "--store", str(store), "--key", key,
           "--n-neighbors", str(nn), "--min-dist", str(md), "--variant", variant, "--runs", *runs]
    if prefix:
        cmd += ["--prefix", str(prefix)]
    t = time.perf_counter()
    load1 = loadavg()
    p = subprocess.run(cmd, check=False, capture_output=True, text=True, env=dict(os.environ, **(env or {})))
    if p.returncode:
        raise RuntimeError(f"{ds} {nn}/{md} {variant}: {p.stderr[-2000:]}")
    res = json.loads(p.stdout.strip().splitlines()[-1])
    res["wall_s"] = time.perf_counter() - t
    res["load1_launch"] = load1
    return res


# ---- metrics --------------------------------------------------------------------------------------
def labelsets(ds, store):
    import anndata
    import pandas as pd

    obs = anndata.read_zarr(store).obs
    out = {}
    col = next(c for c in ("leiden", "cluster", "clusters") if c in obs.columns)
    out["leiden"] = obs[col].astype(str).to_numpy()
    tsv = Path(store).parent / f"{ds}.labels.tsv"
    if tsv.is_file():
        lab = pd.read_csv(tsv, sep="\t").set_index("barcode")["label"].astype(str)
        got = lab.reindex(obs.index)
        assert got.notna().all(), f"{ds}: labels missing for {got.isna().sum()} cells"
        out["annot"] = got.to_numpy()
    return out


def knn_idx(x, k=K):
    from sklearn.neighbors import NearestNeighbors

    i = NearestNeighbors(n_neighbors=k + 1).fit(x).kneighbors(x, return_distance=False)
    n = len(x)
    selfpos = i == np.arange(n)[:, None]  # the cell itself; with duplicate points it may not be in the k+1
    selfpos[~selfpos.any(axis=1), -1] = True
    return i[~selfpos].reshape(n, k)


def overlap(a, b):
    return float(((a[:, :, None] == b[:, None, :]).sum(axis=(1, 2)) / a.shape[1]).mean())


def purity(idx, lab):
    return float((lab[idx] == lab[:, None]).mean())


def metrics(a):
    from scipy.spatial import procrustes
    from sklearn.manifold import trustworthiness
    from sklearn.metrics import silhouette_score

    from cellTools.ui import umap as U

    rows = []
    for ds, (store, key) in paths(a.work).items():
        pcs = U._read_pca(store, None)
        n = len(pcs)
        sub = np.sort(np.random.default_rng(0).choice(n, min(SUB, n), replace=False))
        labs = labelsets(ds, store)
        pca_nn = knn_idx(pcs)
        for nn, md in SETTINGS:
            d = Path(a.work) / "layouts" / f"{ds}_{nn}_{md}"
            lay = {f"{v}.{r}": np.load(d / f"{v}.{r}.npy") for v in VARIANTS for r in SEEDED + UNSEEDED}
            nbr = {k: knn_idx(v) for k, v in lay.items()}

            def add(kind, group, x, y, metric, value, nn=nn, md=md, ds=ds):
                rows.append([ds, nn, md, kind, group, x, y, metric, f"{value:.6g}", ""])

            # per layout: trustworthiness vs PCA space, silhouette and 15-NN purity of the labels in 2-D
            for k, e in lay.items():
                add("layout", "single", k, "", "trustworthiness", trustworthiness(pcs[sub], e[sub], n_neighbors=K))
                for ln, lab in labs.items():
                    add("layout", "single", k, "", f"silhouette_{ln}", silhouette_score(e[sub], lab[sub]))
                    add("layout", "single", k, "", f"purity_{ln}", purity(nbr[k], lab))
            for ln, lab in labs.items():
                rows.append([ds, nn, md, "layout", "single", "pca", "", f"silhouette_{ln}",
                             f"{silhouette_score(pcs[sub], lab[sub]):.6g}", ""])
                rows.append([ds, nn, md, "layout", "single", "pca", "", f"purity_{ln}", f"{purity(pca_nn, lab):.6g}", ""])
            # 15-NN overlap of a 2-D layout with the exact 15-NN of the PCA space (how much of the graph survives)
            for k in lay:
                add("layout", "single", k, "", "overlap_with_pca_knn", overlap(nbr[k], pca_nn))

            pairs = {
                "plain s0 vs plain s1..4 (seed baseline)": [("plain.s0", f"plain.s{j}") for j in range(1, 5)],
                "pre s0 vs pre s1..4 (seed baseline)": [("pre.s0", f"pre.s{j}") for j in range(1, 5)],
                "plain s0 vs pre s0..4": [("plain.s0", f"pre.s{j}") for j in range(5)],
                "plain s_i vs pre s_i (same seed)": [(f"plain.s{j}", f"pre.s{j}") for j in range(5)],
                "plain u_i vs plain u_j (unseeded)": [(f"plain.u{i}", f"plain.u{j}") for i in range(5) for j in range(i + 1, 5)],
                "pre u_i vs pre u_j (unseeded)": [(f"pre.u{i}", f"pre.u{j}") for i in range(5) for j in range(i + 1, 5)],
                "plain s0 vs plain u0..4": [("plain.s0", f"plain.u{j}") for j in range(5)],
                "pre s0 vs pre u0..4": [("pre.s0", f"pre.u{j}") for j in range(5)],
                "plain u0..4 vs pre u0..4 (matched)": [(f"plain.u{j}", f"pre.u{j}") for j in range(5)],
            }
            for g, ps in pairs.items():
                for x, y in ps:
                    add("pair", g, x, y, "overlap", overlap(nbr[x], nbr[y]))
                    add("pair", g, x, y, "procrustes", procrustes(lay[x], lay[y])[2])
            print("metrics", ds, nn, md, flush=True)
    return rows


def write_tsv(rows, mode="w"):
    with open(TSV, mode) as f:
        if mode == "w":
            f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")


def layouts(a):
    work = Path(a.work)
    jobs = []
    for ds, (store, key) in paths(work).items():
        for nn, md in SETTINGS:
            d = work / "layouts" / f"{ds}_{nn}_{md}"
            d.mkdir(parents=True, exist_ok=True)
            for v in VARIANTS:
                if not (d / f"{v}.json").is_file():
                    jobs.append((ds, store, key, nn, md, v, d))

    def go(j):
        ds, store, key, nn, md, v, d = j
        res = spawn(ds, store, key, nn, md, v, SEEDED + UNSEEDED, prefix=d / "x")
        for r in SEEDED + UNSEEDED:
            (d / f"x.{v}.{r}.npy").rename(d / f"{v}.{r}.npy")
        (d / f"{v}.json").write_text(json.dumps(res))
        print("layouts done", ds, nn, md, v, f"{res['wall_s']:.0f}s", flush=True)

    with ThreadPoolExecutor(a.jobs) as ex:
        list(ex.map(go, jobs))
    write_tsv(metrics(a))
    print("wrote", TSV)


def timing(a):
    rows, work = [], Path(a.work)
    nn, md = SETTINGS[0]
    runs = ["s0", "s0", "u", "u"]  # fresh-process fit, then the same fit again in the same process
    for ds, (store, key) in paths(work).items():
        for v in VARIANTS:
            for cache, rep in [("cold", 0)] + [("warm", r) for r in range(2)]:
                env = {}
                if cache == "cold":  # an empty numba cache: compile everything, as after an install
                    cd = work / "numba_cold" / f"{ds}_{v}"
                    cd.mkdir(parents=True, exist_ok=True)
                    env["NUMBA_CACHE_DIR"] = str(cd)
                res = spawn(ds, store, key, nn, md, v, runs, env=env)
                g = f"{v}/{cache}"
                add = lambda metric, val, aa="proc": rows.append(  # noqa: E731
                    [ds, nn, md, "time", g, aa, rep, metric, f"{val:.4g}", f"{res['load1_launch']:.1f}"])
                add("wall_s", res["wall_s"])
                add("import_s", res["import_s"])
                add("load_pca_s", res["load_s"])
                for i, r in enumerate(res["runs"]):
                    seq = "first" if i in (0, 2) else "second"
                    nm = f"{r['name'][0]}_{seq}"
                    add("knn_read_s", r["knn_s"], nm)
                    add("fit_s", r["fit_s"], nm)
                print("time", ds, g, rep, f"wall {res['wall_s']:.1f}s load1 {res['load1_launch']:.1f}", flush=True)
    write_tsv(rows, "a")


# ---- report ---------------------------------------------------------------------------------------
def report(a):
    import pandas as pd

    t = pd.read_csv(TSV, sep="\t")
    f = lambda s: f"{s.mean():.3f} ({s.min():.3f}-{s.max():.3f})" if len(s) > 1 else f"{s.iloc[0]:.3f}"  # noqa: E731
    for ds in t["dataset"].unique():
        for (nn, md), g in t[(t.dataset == ds) & (t.kind != "time")].groupby(["n_neighbors", "min_dist"]):
            print(f"\n### {ds}, n_neighbors {nn}, min_dist {md}\n")
            p = g[g.kind == "pair"]
            print("| pair group | 15-NN overlap | Procrustes disparity |\n|---|---|---|")
            for grp, q in p.groupby("group", sort=False):
                print(f"| {grp} | {f(q[q.metric == 'overlap'].value)} | {f(q[q.metric == 'procrustes'].value)} |")
            s = g[g.kind == "layout"].copy()
            s["set"] = s.a.str.replace(r"\d+$", "", regex=True)
            metrics_ = sorted(m for m in s.metric.unique())
            print("\n| layouts | " + " | ".join(metrics_) + " |\n|---|" + "---|" * len(metrics_))
            for st, q in s.groupby("set", sort=False):
                print(f"| {st} | " + " | ".join(f(q[q.metric == m].value) if (q.metric == m).any() else "" for m in metrics_) + " |")
    tt = t[t.kind == "time"]
    if len(tt):
        print("\n### time\n")
        print("| dataset | variant/cache | wall (fresh process) | import | first fit s0 | second fit s0 | first unseeded | second unseeded | knn read (pre) | load1 at launch |")
        print("|---|---|---|---|---|---|---|---|---|---|")
        for (ds, grp), q in tt.groupby(["dataset", "group"], sort=False):
            def m(metric, aa=None):
                z = q[(q.metric == metric) & ((q.a == aa) if aa else True)]
                return f"{z.value.mean():.1f}" if len(z) else ""
            print(f"| {ds} | {grp} (n={q.b.nunique()}) | {m('wall_s')} | {m('import_s')} | "
                  f"{m('fit_s', 's_first')} | {m('fit_s', 's_second')} | {m('fit_s', 'u_first')} | {m('fit_s', 'u_second')} | "
                  f"{m('knn_read_s', 's_first')} | {q.load1.mean():.0f} |")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["prep", "layouts", "time", "report", "worker"])
    ap.add_argument("--work", default=str(TMP / "umappk"))
    ap.add_argument("--bin-dir", default=str(TMP / "cargo-target-analysis-umap-precomputed-knn" / "release"))
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--store")
    ap.add_argument("--key")
    ap.add_argument("--n-neighbors", type=int)
    ap.add_argument("--min-dist", type=float)
    ap.add_argument("--variant", choices=VARIANTS)
    ap.add_argument("--runs", nargs="+")
    ap.add_argument("--prefix")
    a = ap.parse_args()
    {"prep": prep, "layouts": layouts, "time": timing, "report": report, "worker": worker}[a.cmd](a)


if __name__ == "__main__":
    main()
