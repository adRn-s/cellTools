#!/usr/bin/env python
"""Stage-wise parity of cellTools vs scverse (scanpy + SnapATAC2 + muon) on brain10k.

Each stage is compared on shared cells with noise-floor-aware metrics, so a per-cell
neighbourhood change is caught while Leiden's own seed noise is not reported as a bug.

    python docs/benchmarks/stage_parity.py --scverse ../sc10k/results --ours /tmp/s9/rep1

--scverse is the sc10k results dir; the scverse run is read from its A/ subdir:
rna.h5ad (X_pca, n15_*), atac.h5ad (n15_*), wnn.h5mu (wnn15_*, obs rna:mod_weight) and
clusters.tsv.gz (*_leiden_r1_k15 labels, NaN outside a modality). All graphs are k=15,
matching the -k 15 cellTools runs in bench_pipeline.py.

Known differences, handled rather than failed:
- Cell sets differ slightly: each stage is restricted to cells present in both runs and
  labelled by scverse. Our QC-failed cells (leiden == "-1") are dropped first.
- Genes: scverse var_names are symbols, cellTools uses Ensembl ids. No gene-level check
  is made, so nothing is joined.
- ATAC: both use the Cell Ranger peak set, but the embeddings differ: scverse TF-IDF + LSI
  (components 2:30), cellTools cosine spectral (cellSpectral-atac). Only graph and label checks
  are made; the embeddings are not compared. The ATAC kNN overlap is printed, not gated.
- WNN: scverse WNN uses the LSI ATAC embedding, cellTools the spectral one, so the
  WNN graph and the RNA modality weights are not expected to match tightly (peaks run:
  edge Jaccard 0.25, weight corr 0.55; tiles run: 0.19, 0.56). These gates print FAIL
  with the reason `reference ATAC embedding differs (spectral vs TF-IDF LSI)`
  when they fail and do not set the exit code. RNA gates and all modularity gates always
  count. `--stages wnn_seurat` instead exercises a strict Seurat WNN check on sc10k A's
  matching RNA PCA and TF-IDF LSI embeddings; it is not a pipeline-output gate.
- RNA preprocessing: sc10k pipeline A must use HVG flavor 'seurat_v3' on counts and scale
  clip 10 (sc10k commit fdcb016 onward); with the older flavor 'seurat' the RNA gates fail
  (kNN overlap 0.135, ARI 0.24).

Needs: anndata, zarr, pandas, scikit-learn, igraph, h5py, hdf5plugin (scverse h5ad uses blosc).
Exit code 1 if any gate outside the embedding-affected list fails.
"""
import argparse
import random
import sys
from pathlib import Path

import anndata as ad
import h5py
import hdf5plugin  # noqa: F401  (registers blosc for the scverse h5ad/h5mu files)
import igraph as ig
import numpy as np
import pandas as pd
import zarr
from anndata.io import read_elem
from bench_pipeline import AZIMUTH, ami_macro_f1
from scipy.sparse import csr_matrix
from sklearn.metrics import adjusted_rand_score
from sklearn.neighbors import NearestNeighbors

RESULTS_R10K = Path("/scratch/local/nano/home/bioinfo/r10k/results")  # Seurat WNN reference (k=15)


def azimuth_print(names, lab):
    """AMI and macro-F1 vs Azimuth broad labels on the shared cells; printed, not gated."""
    az = pd.read_csv(AZIMUTH, index_col="barcode")["broad_cell_type"].reindex(names).values
    ok = pd.notna(az)
    ami, mf1 = ami_macro_f1(np.asarray(lab).astype(str)[ok], az[ok].astype(str))
    print(f"  vs Azimuth broad (not gated): AMI {ami:.4f}, macro-F1 {mf1:.4f}")

FAILS = []
REF_FAILS = []


def gate(name, value, minimum, ref_differs=False):
    ok = value >= minimum
    print(f"  {'ok  ' if ok else 'FAIL'} {name}: {value:.4f} (min {minimum:.4f})")
    if not ok and ref_differs:
        print("       reason: reference ATAC embedding differs (spectral vs TF-IDF LSI)")
        REF_FAILS.append(name)
    elif not ok:
        FAILS.append(name)


def rows(G):
    G = G.tocsr()
    return [set(G.indices[G.indptr[i]:G.indptr[i + 1]]) - {i} for i in range(G.shape[0])]


def exact_sets(X, k=15):
    _, idx = NearestNeighbors(n_neighbors=k + 1).fit(X).kneighbors(X)
    return [set(r[1:]) for r in idx]


def recall(exact, graph_rows, k=15):
    return float(np.mean([len(e & g) / k for e, g in zip(exact, graph_rows)]))


def edge_jaccard(A, B):
    ea, eb = set(zip(*A.nonzero())), set(zip(*B.nonzero()))
    return len(ea & eb) / len(ea | eb)


def leiden(C, seed, res=1.0):
    """igraph Leiden (modularity) on a symmetric weighted graph; reference implementation."""
    C = C.tocoo()
    m = C.row < C.col
    g = ig.Graph(n=C.shape[0], edges=list(zip(C.row[m].tolist(), C.col[m].tolist())), directed=False)
    g.es["weight"] = C.data[m].tolist()
    random.seed(seed)
    ig.set_random_number_generator(random)
    return np.array(g.community_leiden(objective_function="modularity", weights="weight",
                                       resolution=res, n_iterations=-1).membership)


def modularity(C, labels):
    """Newman-Girvan modularity of `labels` on symmetric `C`: sum_{i,j same cluster} (A_ij - k_i k_j / 2m) / 2m.
    Same definition as rust `metrics::modularity` (cellCluster sweep, cellEval)."""
    C = C.tocoo()
    labels = np.asarray(labels)
    deg = np.asarray(C.tocsr().sum(1)).ravel()
    two_m = deg.sum()
    same = labels[C.row] == labels[C.col]
    return float((C.data[same].sum() - (deg[C.row] * deg[C.col])[same].sum() / two_m) / two_m)


def igraph_runs(C, seeds=10):
    """`seeds` igraph Leiden labellings of `C` with their modularities: the noise floor ours must sit inside."""
    runs = [leiden(C, s) for s in range(seeds)]
    return runs, [modularity(C, r) for r in runs]


def read_ours(path, lab):
    """cellTools store. QC-failed cells have a null label (older stores: "-1"), no edges and NaN embedding rows: drop them."""
    a = ad.read_zarr(zarr.open_group(str(path), mode="r", use_consolidated=False))
    return a[(a.obs[lab].notna() & (a.obs[lab].astype(str) != "-1")).values].copy()


def read_scverse(path, obsm=(), obsp=()):
    """scverse h5ad/h5mu, element-wise: obs index and DataFrame, named obsm and obsp. X is never loaded."""
    with h5py.File(path, "r") as f:
        obs = read_elem(f["obs"])
        m = {k: np.asarray(read_elem(f[f"obsm/{k}"])) for k in obsm}
        p = {k: read_elem(f[f"obsp/{k}"]).tocsr() for k in obsp}
    return obs, m, p


def align(ours, ref_index, cl, col):
    """Shared cells: in our QC-kept store, in the scverse graph and with a scverse label `col`.
    Returns ours restricted to them, scverse graph row positions and scverse labels as str."""
    lab = cl[col].dropna()
    m = ours.obs_names.isin(ref_index) & ours.obs_names.isin(lab.index)
    cells = ours.obs_names[m]
    return ours[cells].copy(), ref_index.get_indexer(cells), lab.loc[cells].to_numpy().astype(int).astype(str)


def stage_cluster_gate(label, lab_ref, lab_ours, Cours, ref_differs=False):
    """Leiden labels are only defined up to seed noise, so compare to igraph on the same graph.

    Q: ours must be no lower than the lowest igraph seed's modularity on our graph, minus 0.01.
    ARI: ours vs the scverse labels must reach the lowest ARI vs the scverse labels over the same
    10 igraph runs, i.e. ours must be at least as close to scverse as the worst igraph seed.
    """
    runs, qs = igraph_runs(Cours)
    q_ours = modularity(Cours, lab_ours)
    ari_ours = adjusted_rand_score(lab_ref, lab_ours)
    aris = [adjusted_rand_score(lab_ref, r) for r in runs]
    print(f"  clusters: scverse {len(set(lab_ref))}, ours {len(set(lab_ours))}, igraph {min(len(set(r)) for r in runs)}-{max(len(set(r)) for r in runs)}")
    print(f"  Q on our graph: ours {q_ours:.4f}, igraph 10 seeds min {min(qs):.4f} mean {np.mean(qs):.4f} max {max(qs):.4f}")
    print(f"  ARI vs scverse: ours {ari_ours:.3f}, igraph 10 seeds min {min(aris):.3f} mean {np.mean(aris):.3f} max {max(aris):.3f}")
    gate(f"{label} modularity vs igraph seed min - 0.01", q_ours, min(qs) - 0.01)
    gate(f"{label} ARI vs scverse vs lowest igraph-seed ARI", ari_ours, min(aris), ref_differs)


def rna(sv, ours):
    print("RNA")
    obs, obsm, obsp = read_scverse(sv / "rna.h5ad", obsm=["X_pca"], obsp=["n15_connectivities"])
    cl = pd.read_csv(sv / "clusters.tsv.gz", sep="\t", index_col="barcode")
    o, pos, lab_ref = align(read_ours(ours / "rna.zarr", "leiden"), obs.index, cl, "rna_leiden_r1_k15")
    print(f"  cells shared: {o.n_obs}")
    A, B = obsm["X_pca"][pos], np.asarray(o.obsm["X_pca"])
    gate("min per-PC |corr| (30 PCs)", min(abs(np.corrcoef(A[:, i], B[:, i])[0, 1]) for i in range(30)), 0.99)
    ex = exact_sets(A[:, :30])
    gate("kNN recall of ours vs exact on scverse PCs", recall(ex, rows(o.obsp["neighbors_distances"])), 0.95)
    G = obsp["n15_connectivities"][pos][:, pos]
    gate("edge Jaccard of connectivities", edge_jaccard(G, o.obsp["neighbors_connectivities"]), 0.90)
    stage_cluster_gate("RNA", lab_ref, o.obs["leiden"].astype(str).values,
                       o.obsp["neighbors_connectivities"])


def atac(sv, ours):
    print("ATAC")
    obs, _, obsp = read_scverse(sv / "atac.h5ad", obsp=["n15_distances"])
    cl = pd.read_csv(sv / "clusters.tsv.gz", sep="\t", index_col="barcode")
    o, pos, lab_ref = align(read_ours(ours / "atac.zarr", "leiden"), obs.index, cl, "atac_leiden_r1_k15")
    print(f"  cells shared: {o.n_obs}")
    Dref = obsp["n15_distances"][pos][:, pos]
    print(f"  kNN overlap of our graph vs scverse n15 (k=15, not gated: spectral vs LSI embedding): "
          f"{recall(rows(Dref), rows(o.obsp['neighbors_distances'])):.4f}")
    stage_cluster_gate("ATAC", lab_ref, o.obs["leiden"].astype(str).values, o.obsp["neighbors_connectivities"])
    azimuth_print(o.obs_names, o.obs["leiden"].astype(str).values)


def wnn(sv, ours):
    print("WNN")
    obs, _, obsp = read_scverse(sv / "wnn.h5mu", obsp=["wnn15_connectivities"])
    cl = pd.read_csv(sv / "clusters.tsv.gz", sep="\t", index_col="barcode")
    o, pos, lab_ref = align(read_ours(ours / "wnn.zarr", "wnn_leiden"), obs.index, cl, "wnn_leiden_r1_k15")
    print(f"  cells shared: {o.n_obs}")
    Cs = obsp["wnn15_connectivities"][pos][:, pos]
    Co = o.obsp["wnn_connectivities"]
    # floors measured from muon seed-to-seed noise (seed 42 vs 1 and 2): corr .942/.947, Jaccard .843/.849
    gate("edge Jaccard of wnn_connectivities", edge_jaccard(Cs, Co), 0.83, True)
    ws = obs["rna:mod_weight"].to_numpy()[pos]
    gate("RNA modality weight corr", float(np.corrcoef(ws, o.obs["rna_weight"].to_numpy())[0, 1]), 0.92, True)
    stage_cluster_gate("WNN", lab_ref, o.obs["wnn_leiden"].astype(str).values, Co, ref_differs=True)
    azimuth_print(o.obs_names, o.obs["wnn_leiden"].astype(str).values)

def wnn_seurat(sv, ours):
    """WNN vs Seurat (r10k) on the sc10k A embeddings (RNA PCA + TF-IDF LSI), k=15, Seurat kernels + L2 (defaults).

    `ours/wnn.zarr` must come from cellWNN run on the sc10k A embeddings, not on the pipeline's
    spectral ATAC embedding (that one differs from Seurat's, see module docstring). The
    r10k Seurat results are read from RESULTS_R10K.

    Measured (defaults, sc10k A embeddings, 9630 cells): edge Jaccard 0.914, RNA weight
    corr 0.972, ARI 0.615 (28 Leiden clusters). Floors sit below those. `--muon --no-l2-norm`
    gives about 0.41 / 0.33. Seurat is deterministic here, so the margin only absorbs Leiden
    seed noise; annoy vs exact kNN alone caps edge Jaccard near 0.93.
    """
    print("WNN vs Seurat (sc10k A embeddings)")
    seurat_idx = pd.read_csv(RESULTS_R10K / "wnn_k15_nn_idx.tsv.gz", sep="\t", index_col=0) - 1  # file is 1-indexed
    seurat_weights = pd.read_csv(RESULTS_R10K / "wnn_weights.tsv.gz", sep="\t", index_col=0)
    seurat_cl = pd.read_csv(RESULTS_R10K / "clusters.tsv.gz", sep="\t", index_col=0)["wnn_leiden_r1_k15"].astype(str)

    o = read_ours(ours / "wnn.zarr", "wnn_leiden")
    common = np.intersect1d(o.obs_names, seurat_idx.index)
    print(f"  cells shared: {len(common)}")

    pos_o = [o.obs_names.get_loc(c) for c in common]
    pos_s = [seurat_idx.index.get_loc(c) for c in common]

    # Build Seurat connectivity from k=15 nn_idx (symmetrized)
    n = len(seurat_idx)
    rows = np.repeat(np.arange(n), 15)
    cols = seurat_idx.values.ravel()
    C_seurat = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    C_seurat = (C_seurat + C_seurat.T) > 0
    C_seurat = C_seurat.astype(np.float32)

    Co = o.obsp["wnn_connectivities"]
    E1 = set(zip(*C_seurat[pos_s][:, pos_s].nonzero()))
    E2 = set(zip(*Co[pos_o][:, pos_o].nonzero()))
    jaccard = len(E1 & E2) / len(E1 | E2)
    gate("WNN-Seurat edge Jaccard", jaccard, 0.85)

    # RNA weight correlation (k=15 column)
    w1 = seurat_weights.loc[common, "RNA.weight_k15"].values
    w2 = o.obs.iloc[pos_o]["rna_weight"].values
    gate("WNN-Seurat RNA weight corr", float(np.corrcoef(w1, w2)[0, 1]), 0.93)

    # ARI vs Seurat clusters
    ari = adjusted_rand_score(o.obs.iloc[pos_o]["wnn_leiden"].astype(str).values,
                              seurat_cl.loc[common].values)
    gate("WNN-Seurat ARI", ari, 0.55)

    azimuth_print(o.obs_names, o.obs["wnn_leiden"].astype(str).values)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scverse", required=True, type=Path, help="sc10k results dir; reads its A/ subdir")
    ap.add_argument("--ours", required=True, type=Path, help="dir with rna.zarr, atac.zarr, wnn.zarr")
    ap.add_argument("--stages", default="rna,atac,wnn")
    args = ap.parse_args()
    sv = args.scverse / "A"
    for s in args.stages.split(","):
        {"rna": rna, "atac": atac, "wnn": wnn, "wnn_seurat": wnn_seurat}[s](sv, args.ours)
    if REF_FAILS:
        print("\nreference-affected FAIL (spectral vs LSI, not counted): " + ", ".join(REF_FAILS))
    print("\nFAILED: " + ", ".join(FAILS) if FAILS else "\nall gates not affected by the ATAC embedding passed")
    sys.exit(1 if FAILS else 0)
