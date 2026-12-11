"""Writes docs/benchmarks/umap_rs_eval_{brain10k,bmmc,pbmc3k,timing}.ipynb (unexecuted). Execute with
   jupyter nbconvert --to notebook --execute --inplace docs/benchmarks/umap_rs_eval_<name>.ipynb
(needs docs/benchmarks/umap_rs_eval_prep.py run first and the umaprs-eval binaries built, see umap_rs_eval.md)."""
from pathlib import Path

import nbformat as nbf

HERE = Path(__file__).resolve().parent


def md(s):
    return nbf.v4.new_markdown_cell(s.strip("\n"))


def code(s):
    return nbf.v4.new_code_cell(s.strip("\n"))


SETUP = '''
import sys, warnings
from pathlib import Path
sys.path.insert(0, str(Path.cwd()))  # nbconvert runs with cwd = docs/benchmarks
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from IPython.display import display
import umap_rs_eval_lib as L
from umap.umap_ import find_ab_params
plt.rcParams["figure.dpi"] = 100

DS = "{ds}"
d = L.load(DS)
n = len(d["X"])
K = d["ct15"][0].shape[1]               # 16 columns = self + 15 exact neighbours (cellNeighbors -k 15) = scanpy n_neighbors 16
COL = d["labels"] if d["labels"] is not None else d["leiden"].astype(str)
COLNAME = "{labelname}" if d["labels"] is not None else "Leiden cluster (no labels for this set)"
ROWS = []
def rec(exp, tool, variant, metrics, **kw):
    for m, v in metrics.items():
        ROWS.append(dict(dataset=DS, experiment=exp, tool=tool, variant=variant, metric=m, value=float(v), **kw))
print(f"{{DS}}: {{n}} cells, PCA dims {{d['X'].shape[1]}}, graph columns {{K}} (ct15) / {{d['ct49'][0].shape[1]}} (ct49), {{d['leiden'].max()+1}} Leiden clusters" + (f", {{len(set(d['labels']))}} labels" if d["labels"] is not None else ""))
ref = L.high_d_reference(d)
print("silhouette in the 50-D PCA space itself (reference for the 2-D numbers):", {{k: round(v, 3) for k, v in ref.items()}})
rec("reference", "pca50", "high-D", ref)
'''

ABLATION = '''
REF_INIT = L.OUT / f"{DS}_init_s0.npy"
Yref, jref = L.run_learn(d, K, seed=0, init="spectral", threads=1, save_init=REF_INIT, tag=f"ul_{DS}_ref")
ini = f"npy:{REF_INIT}"          # umap-learn's own spectral initial layout (seed 0), handed to umap-rs
a01, b01 = find_ab_params(1.0, 0.1)
variants = {
    "umap-learn 0.5.12 (seed 0, spectral)": None,
    "umap-rs 0.4.5 as published: fit() semantics": dict(variant="asis", chunk=0),
    "umap-rs 0.4.5 as published: step_epochs(1)": dict(variant="asis", chunk=1),
    "umap-rs + tail aliased (patch 1)": dict(variant="alias", chunk=0),
    "umap-rs + kernel fixed (patch 2)": dict(variant="kernel", chunk=0),
    "umap-rs + both patches": dict(variant="fixed", chunk=0),
    "umap-rs + both patches + umap-learn a,b": dict(variant="fixed", chunk=0, a=float(a01), b=float(b01)),
}
Ys, rows = {}, []
for name, kw in variants.items():
    if kw is None:
        Y, j = Yref, jref
    else:
        Y, j = L.run_rs(d, K, init=ini, threads=16, tag=f"abl_{DS}_{kw['variant']}_{kw['chunk']}_{'ab' if 'a' in kw else 'own'}", **kw)
    Ys[name] = Y
    q, ag = L.quality(d, Y), L.agreement(Yref, Y, d["leiden"])
    rows.append(dict(variant=name, a=round(j["a"], 4), b=round(j["b"], 4), **{k: round(v, 3) for k, v in q.items()}, **{"procrustes_vs_umap-learn": round(ag["procrustes"], 3), "knn_overlap_vs_umap-learn": round(ag["knn_overlap"], 3), "centroid_rho_vs_umap-learn": round(ag["centroid_rho"], 3)}))
    rec("ablation", "umap-learn" if kw is None else "umap-rs", name, {**q, **{f"{k}_vs_umap-learn": v for k, v in ag.items()}})
abl = pd.DataFrame(rows).set_index("variant")
display(abl)
'''

ABL_FIG = '''
fig, axes = plt.subplots(2, 4, figsize=(15, 7.4))
for ax, (name, Y) in zip(axes.ravel(), Ys.items()):
    L.scatter(ax, Y, COL, title=name, s=1.2 if n < 5000 else 0.6)
for ax in axes.ravel()[len(Ys):]:
    ax.axis("off")
axes.ravel()[-1].set_title(f"colour: {COLNAME}", fontsize=8); axes.ravel()[-1].axis("on"); axes.ravel()[-1].set_xticks([]); axes.ravel()[-1].set_yticks([])
plt.tight_layout(); plt.show()
'''

SIDE = '''
Yasis, Yfix = Ys["umap-rs 0.4.5 as published: fit() semantics"], Ys["umap-rs + both patches"]
panels = [("umap-learn (seed 0)", Yref), ("umap-rs 0.4.5 as published", Yasis), ("umap-rs + both patches", Yfix)]
rowsdef = [("Leiden cluster (cellCluster, ct15 connectivities)", d["leiden"].astype(str))] + ([(COLNAME, d["labels"])] if d["labels"] is not None else [])
fig, axes = plt.subplots(len(rowsdef), 3, figsize=(15, 5 * len(rowsdef)), squeeze=False)
for r, (cname, c) in enumerate(rowsdef):
    for cidx, (t, Y) in enumerate(panels):
        L.scatter(axes[r, cidx], Y, c, title=f"{t}\\ncolour: {cname}", s=1.2 if n < 5000 else 0.6, legend=(cidx == 2))
plt.tight_layout(); plt.show()
'''

SEEDS = '''
SEEDS = [0, 1, 2, 3, 4]
res = {}  # (mode, tool, seed) -> layout

def ul_spec(s): return L.run_learn(d, K, seed=s, init="spectral", threads=1, save_init=L.OUT / f"{DS}_init_s{s}.npy", tag=f"seed_{DS}_ul_spec_{s}")
def ul_rand(s): return L.run_learn(d, K, seed=s, init="random", threads=1, tag=f"seed_{DS}_ul_rand_{s}")
for s, (Y, j) in zip(SEEDS, L.pmap(ul_spec, SEEDS, 5)): res[("spectral", "umap-learn", s)] = Y
for s, (Y, j) in zip(SEEDS, L.pmap(ul_rand, SEEDS, 5)): res[("random", "umap-learn", s)] = Y
for s in SEEDS:
    for var, lab in (("fixed", "umap-rs + both patches"), ("asis", "umap-rs 0.4.5 as published")):
        res[("spectral", lab, s)] = L.run_rs(d, K, init=f"npy:{L.OUT / f'{DS}_init_s{s}.npy'}", variant=var, threads=16, tag=f"seed_{DS}_{var}_spec_{s}")[0]
        res[("random", lab, s)] = L.run_rs(d, K, init="random", seed=s, variant=var, threads=16, tag=f"seed_{DS}_{var}_rand_{s}")[0]
# umap-rs: SAME init, repeated runs -> only the SGD's own nondeterminism (unseeded rand::rng() + data races)
rep = [L.run_rs(d, K, init=ini, variant="fixed", threads=16, tag=f"seed_{DS}_fixed_rep_{r}")[0] for r in range(5)]
# umap-learn seeded is deterministic: same seed twice
Yul2, _ = L.run_learn(d, K, seed=0, init="spectral", threads=1, tag=f"seed_{DS}_ul_spec_0_again")
print("umap-learn seed 0 run twice, Procrustes disparity:", round(L.procrustes_disparity(res[("spectral", "umap-learn", 0)], Yul2), 6))
'''

SEED_FIG = '''
tools = ["umap-learn", "umap-rs + both patches", "umap-rs 0.4.5 as published"]
for mode in ("spectral", "random"):
    fig, axes = plt.subplots(3, 5, figsize=(15, 9.3))
    for r, t in enumerate(tools):
        for c, s in enumerate(SEEDS):
            L.scatter(axes[r, c], res[(mode, t, s)], COL, title=f"{t}, seed {s}" if r == 0 or c == 0 else f"seed {s}", s=0.8 if n < 5000 else 0.4)
        axes[r, 0].set_ylabel(t, fontsize=8)
    fig.suptitle(f"{mode} init, {K} columns (n_neighbors={K}), min_dist 0.1; colour: {COLNAME}.  umap-learn: random_state=seed (single thread, deterministic).  "
                 "umap-rs: only the init follows the seed", fontsize=9)
    plt.tight_layout(); plt.show()
'''

SEED_STATS = '''
import itertools
def pair_stats(Ys_):
    v = [L.agreement(a, b, d["leiden"]) for a, b in itertools.combinations(Ys_, 2)]
    return {k: np.mean([x[k] for x in v]) for k in v[0]}
def cross_stats(A, B):
    v = [L.agreement(a, b, d["leiden"]) for a, b in zip(A, B)]
    return {k: np.mean([x[k] for x in v]) for k in v[0]}
rows = []
for mode in ("spectral", "random"):
    U = [res[(mode, "umap-learn", s)] for s in SEEDS]
    F = [res[(mode, "umap-rs + both patches", s)] for s in SEEDS]
    A = [res[(mode, "umap-rs 0.4.5 as published", s)] for s in SEEDS]
    for lab, st in ((f"{mode}: umap-learn vs umap-learn (5 seeds, 10 pairs)", pair_stats(U)),
                    (f"{mode}: umap-rs patched vs umap-rs patched (5 init seeds)", pair_stats(F)),
                    (f"{mode}: umap-rs as published vs itself", pair_stats(A)),
                    (f"{mode}: umap-learn vs umap-rs patched (same seed/init)", cross_stats(U, F)),
                    (f"{mode}: umap-learn vs umap-rs as published (same seed/init)", cross_stats(U, A))):
        rows.append(dict(comparison=lab, **{k: round(v, 3) for k, v in st.items()}))
        rec("seeds", "pair", lab, st)
lab = "spectral: umap-rs patched, SAME init x5 (SGD nondeterminism only)"
st = pair_stats(rep); rows.append(dict(comparison=lab, **{k: round(v, 3) for k, v in st.items()})); rec("seeds", "pair", lab, st)
agr = pd.DataFrame(rows).set_index("comparison"); display(agr)
q = []
for (mode, t, s), Y in res.items():
    r = L.quality(d, Y); q.append(dict(init=mode, tool=t, seed=s, **r)); rec("seeds", t, f"{mode} seed {s}", r, init=mode, seed=s)
q = pd.DataFrame(q).drop(columns="seed"); display(q.groupby(["init", "tool"]).agg(["mean", "std"]).round(3))
'''

SWEEP = '''
KS, MDS = [8, 12, 16, 30, 50], [0.1, 0.4, 0.8]   # martzloff (Seurat): n_neighbors=12, min_dist=0.4
sw = {}
def do_ul(job):
    k, md = job
    init_file = L.OUT / f"{DS}_sweep_init_k{k}.npy"
    return job, L.run_learn(d, k, min_dist=md, seed=-1, init="spectral", threads=8, save_init=init_file if md == MDS[0] else None, tag=f"sweep_{DS}_ul_k{k}_md{md}")
jobs = [(k, md) for k in KS for md in MDS]
# the n_epochs=0 fit that saves the init only runs for md=0.1; run those first so the other two can share it
first = L.pmap(do_ul, [j for j in jobs if j[1] == MDS[0]], 4)
rest = L.pmap(do_ul, [j for j in jobs if j[1] != MDS[0]], 4)
for job, (Y, j) in first + rest: sw[("umap-learn",) + job] = (Y, j)
for k in KS:
    for md in MDS:
        ab_ = find_ab_params(1.0, md)
        for var, lab, kw in (("fixed", "umap-rs + both patches", {}), ("fixed", "umap-rs + both patches + scipy a,b", dict(a=float(ab_[0]), b=float(ab_[1]))), ("asis", "umap-rs 0.4.5 as published", {})):
            sw[(lab, k, md)] = L.run_rs(d, k, min_dist=md, init=f"npy:{L.OUT / f'{DS}_sweep_init_k{k}.npy'}", variant=var, threads=16, tag=f"sweep_{DS}_{var}_{'ab' if kw else 'own'}_k{k}_md{md}", **kw)
rows = []
for (t, k, md), (Y, j) in sw.items():
    q = L.quality(d, Y)
    ag = L.agreement(sw[("umap-learn", k, md)][0], Y, d["leiden"]) if t != "umap-learn" else {}
    rows.append(dict(tool=t, k=k, min_dist=md, a=j["a"], b=j["b"], **q, **{f"{m}_vs_ul": v for m, v in ag.items()}))
    rec("sweep", t, f"k{k}_md{md}", {**q, **{f"{m}_vs_umap-learn": v for m, v in ag.items()}}, k=k, min_dist=md)
swdf = pd.DataFrame(rows)
metric = "sil_label" if d["labels"] is not None else "sil_leiden"
for m in ("trust", metric):
    print(m); display(swdf.pivot_table(index=["tool", "k"], columns="min_dist", values=m).round(3))
print("curve parameters a, b (umap-learn: scipy curve_fit; umap-rs: its own 1000-step gradient descent)")
ab = swdf[swdf.k == 16].groupby(["tool", "min_dist"])[["a", "b"]].first().round(4); display(ab)
'''

SWEEP_FIG = '''
for tool in ("umap-learn", "umap-rs + both patches + scipy a,b"):
    fig, axes = plt.subplots(len(KS), len(MDS), figsize=(11.5, 3.6 * len(KS)))
    for r, k in enumerate(KS):
        for c, md in enumerate(MDS):
            L.scatter(axes[r, c], sw[(tool, k, md)][0], COL, title=f"{tool}: n_neighbors={k}, min_dist={md}", s=0.8 if n < 5000 else 0.4)
    plt.tight_layout(); plt.show()
'''

CLOSE = '''
Path(L.WORK / "results").mkdir(exist_ok=True)
pd.DataFrame(ROWS).to_csv(L.WORK / "results" / f"{DS}.tsv", sep="\\t", index=False)
print(len(ROWS), "rows ->", L.WORK / "results" / f"{DS}.tsv")
'''


def dataset_nb(ds, title, labelname, blurb):
    nb = nbf.v4.new_notebook()
    nb.cells = [
        md(f"""
# umap-rs vs umap-learn on {title}

{blurb}

**Same input for both tools.** Both receive the exact kNN graph `cellNeighbors` wrote (`obsp/ct15_distances`: self first, then 15 neighbours ascending,
16 columns, so `n_neighbors=16`; for the sweeps the first *n* columns of the 50-column `ct49` graph) and, where stated, the same initial layout.
umap-learn 0.5.12 gets it through `precomputed_knn`; umap-rs 0.4.5 (the only version on crates.io) through `learn_manifold(data, knn_indices, knn_dists)` +
`Optimizer`, built by `rust/umaprs-eval` (`umaprs-layout`, reads the zarr store in place).
The kNN step is therefore not part of any number below: this compares the **UMAP layout step only** (fuzzy graph, init, SGD).

**What "umap-rs + patches" means.** umap-rs 0.4.5 as published does not produce a UMAP (section 1). `docs/benchmarks/umap_rs_alias_tail.patch` and
`umap_rs_kernel.patch` fix the two defects (the same two fixed by the open, unmerged upstream PR #6); "both patches" is the code a switch would need, not something
that exists on crates.io today.
"""),
        code(SETUP.format(ds=ds, labelname=labelname)),
        md("""
## 1. What umap-rs 0.4.5 actually produces: ablation of its two defects

Reference = umap-learn, seed 0, spectral init (single thread, deterministic). Every umap-rs row starts from **the same initial layout** (umap-learn's spectral init, which umap-rs
cannot compute itself) and the same graph. Metrics (all 2-D, k=15): `knn_pres` = share of a cell's 15 exact high-D neighbours that are among its 15 nearest in 2-D; `trust` =
trustworthiness T(15); `sil_label` / `sil_leiden` = silhouette of the labels / Leiden clusters in the 2-D layout; `purity_label` = share of a cell's 15 nearest 2-D neighbours with the same label.
`*_vs_umap-learn`: Procrustes disparity (0 = same shape after translation/scale/rotation, 1 = unrelated), overlap of the 15-NN in 2-D, Spearman correlation of between-cluster centroid distances.
"""),
        code(ABLATION),
        code(ABL_FIG),
        md("""
## 2. Side by side: umap-learn, umap-rs as published, umap-rs patched

Coloured by Leiden cluster and by the labels where the set has them. A picture is a hint, not a measurement: it cannot say whether neighbourhoods are right (use `knn_pres`/`trust` above),
the distance between islands and the island sizes have no meaning in any UMAP, and two good layouts can look different (rotations, reflections, island placement).
"""),
        code(SIDE),
        md("""
## 3. Variability across seeds

Five seeds per tool, two initialisations. **umap-learn:** `random_state=seed` (this makes it single-threaded and bit-reproducible, as checked below).
**umap-rs has no seed**: its SGD draws negative samples from `rand::rng()` (OS-seeded thread RNG, one per edge per epoch) and always runs parallel with data races, so "seed" only selects the *initial layout*
(spectral from umap-learn's seeded init, or uniform random in [-10, 10]). The same-init repeat row isolates the nondeterminism of the SGD itself.
"""),
        code(SEEDS),
        code(SEED_FIG),
        code(SEED_STATS),
        md("""
## 4. Parameter sweeps: n_neighbors x min_dist

n_neighbors in {8, 12, 16, 30, 50} x min_dist in {0.1, 0.4, 0.8}. umap-learn runs unseeded/parallel (8 threads), umap-rs 16 threads; umap-rs gets umap-learn's spectral init for that n_neighbors.
umap-rs computes its curve parameters a, b with its own gradient descent, which is far from scipy's `curve_fit` (umap-learn) for min_dist >= 0.4 (table below); "+ scipy a,b" passes umap-learn's values through umap-rs's `ManifoldParams{a,b}` (a configuration option, not a patch). The graph is sliced from the exact kNN lists, so n_neighbors only changes how many of the nearest neighbours are used. (12 and 0.4 are the values martzloff used in Seurat.)
"""),
        code(SWEEP),
        code(SWEEP_FIG),
        md("""
## Reading these numbers

- The two umap-rs defects (section 1) dominate everything else; after the patches umap-rs and umap-learn are close on every metric, and the remaining difference is of the same size as umap-learn vs itself
  across seeds (section 3). Whatever differences remain below that scale are not evidence for either tool.
- umap-rs's own `find_ab_params` is wrong for min_dist >= 0.4 (sweep table): without explicit a, b the layout hardly reacts to min_dist, which matters for martzloff's 0.4.
- Procrustes disparity is dominated by how islands are arranged, which UMAP does not control; the 15-NN overlap and the centroid-distance correlation are the more telling agreement numbers.
- Silhouette of labels in 2-D mostly measures how well the *PCA space* separates them (compare the 50-D reference row at the top), not the layout algorithm.
- One dataset family, one PCA recipe, one graph. Nothing here says anything about other metrics, sparse input, `transform`, or cells with a NaN embedding.
"""),
        code(CLOSE),
    ]
    return nb


TIMING = '''
import sys, warnings, time
from pathlib import Path
sys.path.insert(0, str(Path.cwd()))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from IPython.display import display
import umap_rs_eval_lib as L

SETS = [s for s in ("pbmc3k", "brain10k", "bmmc", "bmmc69k") if (L.STORES / f"{s}.zarr").exists()]
THREADS, REPS = (4, 16), 3
ROWS = []
def add(ds, n, tool, threads, rep, j):
    ROWS.append(dict(dataset=ds, n=n, tool=tool, threads=threads, rep=rep, wall_s=j["wall_s"], peak_rss_mb=j["peak_rss_mb"],
        layout_s=j.get("fit_s"), graph_s=j.get("graph_s"), sgd_s=j.get("sgd_s"), init_s=j.get("init_s"),
        import_s=j.get("import_s"), jit_s=j.get("jit_s"), rss_before_fit_mb=j.get("rss_before_fit_mb")))
'''

TIMING_RUN = '''
for ds in SETS:
    d = L.load(ds); n = len(d["X"]); K = 16
    reps = 1 if n > 30000 else REPS
    ini = L.OUT / f"timing_{ds}_init.npy"
    for th in THREADS:
        # umap-learn: unseeded = parallel SGD (what a UI wanting speed would use). Process starts cold (import + numba JIT in jit_s/import_s; warm numba cache dir).
        for r in range(reps):
            Y, j = L.run_learn(d, K, seed=-1, init="spectral", threads=th, save_init=ini if r == 0 else None, tag=f"time_{ds}_ul_spec_{th}_{r}"); add(ds, n, "umap-learn, spectral init (default)", th, r, j)
            Y, j = L.run_learn(d, K, seed=-1, init="random", threads=th, tag=f"time_{ds}_ul_rand_{th}_{r}"); add(ds, n, "umap-learn, random init", th, r, j)
            Y, j = L.run_rs(d, K, init="random", threads=th, variant="fixed", tag=f"time_{ds}_rsf_{th}_{r}"); add(ds, n, "umap-rs + both patches, random init", th, r, j)
            Y, j = L.run_rs(d, K, init="random", threads=th, variant="asis", tag=f"time_{ds}_rsa_{th}_{r}"); add(ds, n, "umap-rs as published, random init", th, r, j)
    for r in range(reps):  # seeded umap-learn = single threaded, thread count irrelevant
        Y, j = L.run_learn(d, K, seed=0, init="spectral", threads=16, tag=f"time_{ds}_ul_seeded_{r}"); add(ds, n, "umap-learn, seeded (random_state=0, 1 thread)", 1, r, j)
tm = pd.DataFrame(ROWS)
Path(L.WORK / "results").mkdir(exist_ok=True)
tm.to_csv(L.WORK / "results" / "timing_raw.tsv", sep="\\t", index=False)
'''

TIMING_SUM = '''
g = tm.groupby(["dataset", "n", "tool", "threads"], sort=False)
s = g.agg(layout_s=("layout_s", "median"), wall_s=("wall_s", "median"), peak_rss_mb=("peak_rss_mb", "median"), sgd_s=("sgd_s", "median"), graph_s=("graph_s", "median"),
          init_s=("init_s", "median"), import_s=("import_s", "median"), jit_s=("jit_s", "median"), rss_before_fit_mb=("rss_before_fit_mb", "median"), reps=("rep", "count")).round(2).reset_index()
display(s.drop(columns=["import_s", "jit_s", "rss_before_fit_mb", "init_s"]))
'''

TIMING_NOTES = '''
ul = s[s.tool.str.startswith("umap-learn")]
print("umap-learn per-process overhead (median): import", ul.import_s.median().round(1), "s, numba JIT warm-up", ul.jit_s.median().round(1), "s, RSS before the fit", ul.rss_before_fit_mb.median().round(0), "MB")
print("spectral init + graph (umap-learn n_epochs=0 fit, 'init_s'), median per dataset/threads:")
display(s[s.init_s.notna()][["dataset", "threads", "init_s"]].drop_duplicates().reset_index(drop=True))
'''


def timing_nb():
    nb = nbf.v4.new_notebook()
    nb.cells = [
        md("""
# umap-rs vs umap-learn: wall time and peak memory

Same exact kNN graph (16 columns) for both tools, each in its own fresh process (`os.wait4` gives the child's peak RSS), 3 repeats (1 for the 69k-cell set), median reported.
`-p 4` / `-p 16`: umap-rs thread pool (rayon) and `NUMBA_NUM_THREADS` for umap-learn. **umap-learn with a seed is single-threaded** (numba SGD races are disabled when `random_state` is set),
so the seeded row has no thread dimension; the unseeded rows are the fair speed comparison with umap-rs.

Columns: `layout_s` = the layout step as the tool reports it (umap-learn: `fit()` after numba is warm, includes its spectral init when that is the init; umap-rs: `learn_manifold` + optimiser, *without* any init, because umap-rs
has none: `init_s` is what umap-learn needs for graph + spectral init, the cost a caller would pay in Python or elsewhere to feed umap-rs a spectral start). `wall_s` = whole process, including Python/numba start-up
(import + JIT warm-up are reported separately below; the numba cache dir is warm). `peak_rss_mb` = max resident set of the process.
The machine is a shared 128-core node; the timing notebook was run with nothing else of ours running, other users' load is not controlled.
umap-rs as published produces a wrong layout (see the dataset notebooks); its speed is shown only to compare like with like. The patched build is the one that matches umap-learn's output.
"""),
        code(TIMING),
        code(TIMING_RUN),
        code(TIMING_SUM),
        code(TIMING_NOTES),
        md("""
## Reading the table

- Compare umap-learn *unseeded, random init* with umap-rs *patched, random init* for the pure SGD+graph cost; add `init_s` to umap-rs for a spectral start.
- A web UI that starts a fresh Python process per Run pays the import + JIT overhead above on every call; a long-lived worker pays it once.
- Peak RSS: umap-learn's includes the interpreter, numba and scipy (`rss_before_fit_mb`); umap-rs's includes the zarr load and a dense f32 copy of the PCA matrix that its API insists on (`data` is only used for its shape).
- Sizes are 2.7k, 10k, 20k and 69k cells. Behaviour at 10^6 cells is not measured here (upstream quotes 264 M cells in 2 h on 126 cores for the Rust code, not verified).
"""),
        code("""
Path(L.WORK / "results").mkdir(exist_ok=True)
s.to_csv(L.WORK / "results" / "timing.tsv", sep="\\t", index=False)
"""),
    ]
    return nb


def main():
    nbs = {
        "brain10k": dataset_nb("brain10k", "brain10k RNA (10x GEM-X Multiome, human brain, 10,043 cells)", "Azimuth coarse_cell_type",
                               "10,043 cells after QC, PCA 50 (`cellRNA --n-hvg 2000 --n-pcs 50`), exact kNN k=15. Labels: Azimuth `coarse_cell_type` (the same labels the other brain10k notebooks use)."),
        "bmmc": dataset_nb("bmmc", "the BMMC RNA subset (NeurIPS 2021 multiome, 20,000 random cells)", "cell_type",
                           "19,999 cells after QC (20,000 random cells, seed 0, same subset as `scrna_auto_prep.py`), RNA counts through `cellQC-rna` + `cellRNA --n-hvg 2000 --n-pcs 50`, exact kNN k=15. Labels: `cell_type` (22 types)."),
        "pbmc3k": dataset_nb("pbmc3k", "PBMC 3k (2,698 cells)", "-",
                             "2,698 cells after QC (`pbmc3k_raw.h5ad`, raw counts), same cellTools recipe. This set has no labels in the repo, so everything is coloured by Leiden cluster only; silhouette is against those clusters."),
        "timing": timing_nb(),
    }
    for name, nb in nbs.items():
        nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
        nbf.write(nb, HERE / f"umap_rs_eval_{name}.ipynb")
        print("wrote", f"umap_rs_eval_{name}.ipynb")


main()
