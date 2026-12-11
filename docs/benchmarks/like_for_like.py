#!/usr/bin/env python
"""Like-for-like cellTools run on the 10x brain 10k multiome, against R (Seurat/Signac) and pipeline A (scanpy/muon).

Same cells as A (A rna.h5ad / atac.h5ad / wnn.h5mu obs_names), same dims as A (RNA PCs 1:30, ATAC LSI 2:30),
k=20 and k=15. cellTools has only Leiden, so the comparison column is R/A leiden_r1 (k20 and _k15).

Two embedding variants:
  A-emb    cellTools graph + Leiden on A's own embeddings (isolates graph construction and clustering).
  own-emb  cellTools' own embeddings on the same cells: cellRNA-rs PCA (30 PCs used) and cellSpectral-atac-rs on the
           tutorial tiles (QC thresholds set to 0; cells then subset to A's ATAC cells).

Binaries: master's built *-rs binaries, called by absolute path (read-only). The worktree has none built.
Stores are read with use_consolidated=False: the *-rs writers leave root consolidated metadata stale.
`--min-cluster-size 0` so no cell is unassigned (R/A do not drop small clusters).

Output: docs/benchmarks/like_for_like_cellTools.tsv (long format: section, variant, modality, k, metric, setting).
Working files: data/like_for_like/ (gitignored).

Usage: python docs/benchmarks/like_for_like.py [--threads 16] [--bin-dir DIR] [--tiles PATH]
"""
import argparse
import shutil
import subprocess
from pathlib import Path

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import scipy.sparse as sp
import zarr
from sklearn.metrics import adjusted_rand_score as ari

HERE = Path(__file__).resolve()
WORKTREE = HERE.parents[2]
BIO = HERE.parents[3]  # /scratch/local/nano/home/bioinfo
A_DIR = BIO / "sc10k" / "results" / "A"
A_CMP = BIO / "sc10k" / "results" / "compare"
R_DIR = BIO / "r10k" / "results"
H5 = BIO / "sc10k" / "data" / "brain10k" / "10k_Human_Brain_MO_gemx_filtered_feature_bc_matrix.h5"
DEFAULT_BIN = BIO / "scdeeptools" / "rust" / "target" / "release"
DEFAULT_TILES = BIO / "scdeeptools" / "data" / "brain10k_work" / "tiles.zarr"
MODS = ("rna", "atac", "wnn")
KS = (20, 15)
# setting -> (restarts, seeds). "def" = cellTools default restarts 10 (seeds spaced 10 apart); "single" = restarts 1.
SETTINGS = {"def": (10, [0, 10, 20, 30, 40]), "single": (1, [0, 1, 2, 3, 4])}
R_NN = {("rna", 20): "rna_nn_idx.tsv.gz", ("rna", 15): "rna_k15_nn_idx.tsv.gz",
        ("atac", 20): "atac_nn_idx.tsv.gz", ("atac", 15): "atac_k15_nn_idx.tsv.gz",
        ("wnn", 20): "wnn_nn_idx.tsv.gz", ("wnn", 15): "wnn_k15_nn_idx.tsv.gz"}

ap = argparse.ArgumentParser()
ap.add_argument("--threads", type=int, default=16)
ap.add_argument("--bin-dir", type=Path, default=DEFAULT_BIN)
ap.add_argument("--tiles", type=Path, default=DEFAULT_TILES, help="cellTools tutorial tiles.zarr (read only)")
ap.add_argument("--work", type=Path, default=WORKTREE / "data" / "like_for_like")
ap.add_argument("--out", type=Path, default=HERE.parent / "like_for_like_cellTools.tsv")
args = ap.parse_args()
T = str(args.threads)
W = args.work
W.mkdir(parents=True, exist_ok=True)


def bin_(name):
    p = args.bin_dir / f"{name}-rs"
    if not p.exists():
        raise SystemExit(f"missing binary {p}")
    return str(p)


def run(*cmd):
    print("$", " ".join(str(c) for c in cmd), flush=True)
    subprocess.run([str(c) for c in cmd], check=True)


def read_store(path):
    return ad.read_zarr(zarr.open_group(str(path), mode="r", use_consolidated=False))


def fresh(path):
    path = Path(path)
    if path.exists():
        shutil.rmtree(path)
    return path


def write_store(path, names, obsm):
    a = ad.AnnData(obs=pd.DataFrame(index=pd.Index(list(names), dtype=str)))
    for k, v in obsm.items():
        a.obsm[k] = np.asarray(v, dtype=np.float64)
    a.write_zarr(fresh(path))
    return Path(path)


# ---------- 1. inputs: A's cells and embeddings (A-emb), cellTools' own embeddings (own-emb) ----------
rna_a = ad.read_h5ad(A_DIR / "rna.h5ad", backed="r")
atac_a = ad.read_h5ad(A_DIR / "atac.h5ad", backed="r")
names_rna = rna_a.obs_names.astype(str).values
names_atac = atac_a.obs_names.astype(str).values
print(f"A cells: rna {len(names_rna)}, atac {len(names_atac)}", flush=True)

store = {}
REP = {
    "A": {"rna": ("X_pca", 30), "atac": ("X_lsi_2_30", None)},
    "own": {"rna": ("X_pca", 30), "atac": ("X_spectral", None)},
}
store[("A", "rna")] = write_store(W / "A_rna.zarr", names_rna,
                                  {"X_pca": np.asarray(rna_a.obsm["X_pca"])[:, :30]})
# A's LSI 2:30 (drops LSI_1, depth-correlated); same slicing as sc10k/scripts/a3_wnn.py
store[("A", "atac")] = write_store(W / "A_atac.zarr", names_atac,
                                   {"X_lsi_2_30": np.asarray(atac_a.obsm["X_lsi_2_30"])})

run(bin_("cellQC-rna"), "-i", H5, "-o", W / "own_full_rna.qc.zarr")
run(bin_("cellRNA"), "-i", W / "own_full_rna.qc.zarr", "-o", fresh(W / "own_full_rna.zarr"), "--n-hvg", 2000, "--n-pcs", 50, "-p", T)
full = read_store(W / "own_full_rna.zarr")
assert set(names_rna) <= set(full.obs_names), "A RNA cells missing from cellRNA-rs output"
full = full[names_rna].copy()
store[("own", "rna")] = write_store(W / "own_rna.zarr", names_rna, {"X_pca": full.obsm["X_pca"]})

tiles = read_store(args.tiles)
assert set(names_atac) <= set(tiles.obs_names), "A ATAC cells missing from tiles store"
sub = tiles[names_atac].copy()
sub.obsm.clear()
sub.varm.clear()
sub.varp.clear()
sub.obs["pass_qc"] = True  # no gate: every cell of the comparison set is embedded
sub.write_zarr(fresh(W / "own_atac_in.zarr"))
run(bin_("cellSpectral-atac"), "-i", W / "own_atac_in.zarr", "--n-features", 50000, "-p", T)
spec = read_store(W / "own_atac_in.zarr")
assert "X_spectral" in spec.obsm, list(spec.obsm)
assert list(spec.obs_names) == list(names_atac), "cellSpectral-atac changed cell set"
store[("own", "atac")] = write_store(W / "own_atac.zarr", names_atac, {"X_spectral": spec.obsm["X_spectral"]})

# ---------- 2. graphs: cellNeighbors per modality, cellWNN across ----------
for v in ("A", "own"):
    for mod in ("rna", "atac"):
        rep, nd = REP[v][mod]
        for k in KS:
            cmd = [bin_("cellNeighbors"), "-i", store[(v, mod)], "--use-rep", rep, "-k", k,
                   "--key", f"ct{k}", "-p", T]
            if nd:
                cmd += ["--n-dims", nd]
            run(*cmd)
    for k in KS:
        out = fresh(W / f"{v}_wnn_k{k}.zarr")
        cmd = [bin_("cellWNN"), "--input1", store[(v, "rna")], "--input2", store[(v, "atac")],
               "--rep1", REP[v]["rna"][0], "--rep2", REP[v]["atac"][0], "--name1", "rna", "--name2", "atac",
               "-k", k, "--no-l2-norm", "--muon", "-o", out, "-p", T]  # like-for-like with muon: sc10k a3_wnn.py never calls mu.pp.l2norm, and muon.pp.neighbors itself does not normalise (checked against scverse/muon src/muon/pp.py, 2026-12)
        if REP[v]["rna"][1]:
            cmd += ["--n-dims1", REP[v]["rna"][1]]
        run(*cmd)
        store[(v, f"wnn{k}")] = out

# graph_key[(v, mod, k)] = (store path, obsp key of the connectivities)
graph_key = {}
for v in ("A", "own"):
    for mod in ("rna", "atac"):
        for k in KS:
            graph_key[(v, mod, k)] = (store[(v, mod)], f"ct{k}_connectivities")
    for k in KS:
        graph_key[(v, "wnn", k)] = (store[(v, f"wnn{k}")], "wnn_connectivities")

# ---------- 3. clusters: each seed is a column in the graph store ----------
clusters = {}
for (v, mod, k), (path, gkey) in graph_key.items():
    for setting, (restarts, seeds) in SETTINGS.items():
        for s in seeds:
            run(bin_("cellCluster"), "-i", path, "--graph", gkey, "--key-added", f"k{k}_{setting}_s{s}",
                "--seed", s, "--restarts", restarts, "--min-cluster-size", 0, "--resolution", 1, "-p", T)
    obs = read_store(path).obs
    clusters[(v, mod, k)] = obs[[c for c in obs.columns if c.startswith(f"k{k}_")]].astype(str)

# ---------- 4. reference graphs and labels: R (Seurat) and A (scanpy / muon) ----------
R_CL = pd.read_csv(R_DIR / "clusters.tsv.gz", sep="\t", index_col=0)
A_CL = pd.read_csv(A_DIR / "clusters.tsv.gz", sep="\t", index_col=0)


def ref_labels(df, mod, k):
    return df[f"{mod}_leiden_r1" + ("" if k == 20 else "_k15")].dropna().astype(str)


def bin_graph(conn):
    M = sp.csr_matrix(conn).astype(np.float32)
    M.data[:] = 1.0
    M.setdiag(0)
    M.eliminate_zeros()
    return M.tocsr()


def r_graph(path, names):
    """R kNN table: nn1 = self, 1-based indices into the table's own rows. Symmetrised binary graph on `names`."""
    t = pd.read_csv(path, sep="\t", index_col=0)
    bc = t.index.astype(str).values
    pos = pd.Series(np.arange(len(names)), index=names)
    idx = t.values.astype(int) - 1
    src = np.repeat(bc, idx.shape[1])
    dst = bc[idx.ravel()]
    keep = np.isin(src, names) & np.isin(dst, names)
    r = pos.loc[src[keep]].values
    c = pos.loc[dst[keep]].values
    M = sp.csr_matrix((np.ones(len(r), dtype=np.float32), (r, c)), shape=(len(names), len(names)))
    M = ((M + M.T) > 0).astype(np.float32)
    M.setdiag(0)
    M.eliminate_zeros()
    return M.tocsr()


def overlap(M1, M2):
    """Edge Jaccard over all undirected edges, and mean per-cell Jaccard. Both graphs same cell order."""
    inter = M1.multiply(M2).tocsr()
    n_inter = inter.nnz
    edge_j = n_inter / (M1.nnz + M2.nnz - n_inter)
    i_row = np.asarray(inter.sum(1)).ravel()
    u_row = np.asarray(M1.sum(1)).ravel() + np.asarray(M2.sum(1)).ravel() - i_row
    ok = u_row > 0
    return float(edge_j), float(np.mean(i_row[ok] / u_row[ok]))


A_GRAPH = {}  # (mod, k) -> (names, binary graph)
for mod in ("rna", "atac"):
    a = ad.read_h5ad(A_DIR / f"{mod}.h5ad", backed="r")
    for k in KS:
        A_GRAPH[(mod, k)] = (a.obs_names.astype(str).values, bin_graph(a.obsp[f"n{k}_connectivities"][:]))
mdata = md.read_h5mu(A_DIR / "wnn.h5mu")
for k, key in ((20, "wnn_connectivities"), (15, "wnn15_connectivities")):
    A_GRAPH[("wnn", k)] = (mdata.obs_names.astype(str).values, bin_graph(mdata.obsp[key]))

# ---------- 5. metrics ----------
rows = []


def add(section, variant, mod, k, metric, setting, value, n, note=""):
    rows.append(dict(section=section, variant=variant, modality=mod, k=k, metric=metric,
                     setting=setting, value=value, n_cells=n, note=note))


# Reference: A's graph vs R's graph on A's cells. Baseline for the cellTools graph overlaps below.
for mod in MODS:
    for k in KS:
        names_A, gA = A_GRAPH[(mod, k)]
        gR = r_graph(R_DIR / R_NN[(mod, k)], names_A)
        ej, cj = overlap(gA, gR)
        add("graph_overlap", "reference", mod, k, "edge_jaccard_A_vs_R", "-", ej, len(names_A))
        add("graph_overlap", "reference", mod, k, "cell_jaccard_A_vs_R", "-", cj, len(names_A))

for v in ("A", "own"):
    for mod in MODS:
        for k in KS:
            path, gkey = graph_key[(v, mod, k)]
            ct = read_store(path)
            names = ct.obs_names.astype(str).values
            gC = bin_graph(ct.obsp[gkey][:])
            names_A, gA = A_GRAPH[(mod, k)]
            common = pd.Index(names).intersection(pd.Index(names_A))
            gC_s = gC[pd.Index(names).get_indexer(common)][:, pd.Index(names).get_indexer(common)]
            gA_s = gA[pd.Index(names_A).get_indexer(common)][:, pd.Index(names_A).get_indexer(common)]
            ej, cj = overlap(gC_s, gA_s)
            add("graph_overlap", v, mod, k, "edge_jaccard_vs_A", "-", ej, len(common))
            add("graph_overlap", v, mod, k, "cell_jaccard_vs_A", "-", cj, len(common))
            gR = r_graph(R_DIR / R_NN[(mod, k)], names)
            ej, cj = overlap(gC, gR)
            add("graph_overlap", v, mod, k, "edge_jaccard_vs_R", "-", ej, len(names))
            add("graph_overlap", v, mod, k, "cell_jaccard_vs_R", "-", cj, len(names))

            lab = clusters[(v, mod, k)]
            R_lab = ref_labels(R_CL, mod, k)
            A_lab = ref_labels(A_CL, mod, k)
            for setting, (restarts, seeds) in SETTINGS.items():
                cols = {s: lab[f"k{k}_{setting}_s{s}"] for s in seeds}
                pairs = [ari(cols[a], cols[b]) for i, a in enumerate(seeds) for b in seeds[i + 1:]]
                note = f"{len(pairs)} pairs, seeds {seeds}, restarts {restarts}"
                add("seed_floor", v, mod, k, "seed_ari_mean", setting, float(np.mean(pairs)), len(names), note)
                add("seed_floor", v, mod, k, "seed_ari_min", setting, float(np.min(pairs)), len(names), note)
                add("seed_floor", v, mod, k, "seed_ari_max", setting, float(np.max(pairs)), len(names), note)
                s0 = seeds[0]
                for ref_name, ref in (("R", R_lab), ("A", A_lab)):
                    cm = cols[s0].index.intersection(ref.index)
                    add("ari_seed0", v, mod, k, f"ari_vs_{ref_name}", setting,
                        float(ari(cols[s0][cm], ref[cm])), len(cm), f"seed {s0}")
            if k == 20:
                lab15 = clusters[(v, mod, 15)]
                add("k20_vs_k15", v, mod, 20, "ari_seed0", "def", float(ari(lab["k20_def_s0"],
                    lab15.loc[lab.index, "k15_def_s0"])), len(lab))

# R vs A seed-0 reference on the same cell set, for the inside-range check.
for mod in MODS:
    for k in KS:
        R_lab = ref_labels(R_CL, mod, k)
        A_lab = ref_labels(A_CL, mod, k)
        cm = R_lab.index.intersection(A_lab.index)
        add("reference", "R", mod, k, "ari_R_vs_A_seed0", "-", float(ari(R_lab[cm], A_lab[cm])), len(cm))

# Reference seed floors: the R and A leiden_r1 rows of the existing floor tables.
for path, tool in ((R_DIR / "noise_floor_R.tsv", "R"), (R_DIR / "noise_floor_R_wnn.tsv", "R"),
                   (A_CMP / "noise_floor_A.tsv", "A"), (A_CMP / "noise_floor_A_wnn.tsv", "A")):
    t = pd.read_csv(path, sep="\t")
    t = t[(t["kind"] == "seed_vs_seed") & t["clustering"].str.endswith("leiden_r1")]
    for _, r in t.iterrows():
        add("reference_floor", tool, r["modality"], 20, "seed_ari_mean", "reference", float(r["ARI_mean"]), 0,
            f"{path.name}: {r['clustering']} min {r['ARI_min']} max {r['ARI_max']}")

out = pd.DataFrame(rows)
out.to_csv(args.out, sep="\t", index=False, float_format="%.4f")
print(f"wrote {args.out} ({len(out)} rows)", flush=True)
