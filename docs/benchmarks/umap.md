# UMAP in cellStudio: engine and neighbour graph

The UMAP phase of cellStudio draws a 2-D layout for display only. Nothing downstream reads it. This note helps you choose `umap.engine` and, for umap-learn, `precomputed_knn`.

## Datasets and measures

A 6,980-cell mouse dataset taken through the cellStudio phases, brain10k RNA (10,043 cells, Azimuth labels) and a 19,999-cell subset of BMMC (published cell types).
Settings: `n_neighbors` 15, `min_dist` 0.5, euclidean, 50 PCs, 4 threads, 5 seeds.
A cellStudio Run starts a new process, so each timing is one Run in a fresh process on a shared 128-core server. The ratios between engines held in every run.
To compare layouts we use the 15-NN overlap of two 2-D layouts. As a baseline we take two layouts of the same engine that differ only by seed. We also use trustworthiness against the PCA space, plus silhouette and 15-NN purity of the Leiden clusters.

## Which engine

`umapx` (default) is a Rust engine. It lays out the graph of the graph phase, so the graph's `n_neighbors` must be at least UMAP's `n_neighbors` minus one. It has no import or compile time, and for a given seed it gives the same layout at any thread count.
`umap-learn` needs the `umap` extra. Every Run imports it and compiles its numba functions again.

Seconds per Run:

| dataset | umap-learn | umap-learn + `precomputed_knn` | umapx |
|---|---|---|---|
| mouse, 6,980 cells | 36.4 | 23.2 | 5.6 |
| brain10k | 34.5 | 21.7 | 4.2 |
| BMMC | 40.0 | 26.1 | 6.2 |

A long-lived umap-learn process would still need 7-12 s per Run after the first, because the seeded layout itself is single-threaded. That is slower than a fresh umapx Run.

The layouts are equivalent. umapx against umap-learn overlaps as much as two umap-learn seeds do:

| 15-NN overlap | mouse | brain10k | BMMC |
|---|---|---|---|
| umap-learn, seed vs seed | 0.524 | 0.375 | 0.445 |
| umapx, seed vs seed | 0.522 | 0.373 | 0.431 |
| umap-learn vs umapx | 0.518 | 0.374 | 0.429 |

Trustworthiness agrees to 2-3 decimals (mouse 0.954 / 0.953, brain10k 0.928 / 0.928, BMMC 0.975 / 0.974 for umap-learn / umapx).
On the mouse dataset two umapx seeds put the clusters in a different arrangement, while the local structure stayed as usual. If the arrangement matters, compare a few seeds.

Use umap-learn only if the `umapx` binary is not available or you need umap-learn's own neighbour search.

## Precomputed kNN with umap-learn

`precomputed_knn` (advanced, off by default) gives umap-learn the graph of the graph phase instead of its own approximate neighbour search. It needs the euclidean metric and a graph `n_neighbors` of at least UMAP's minus one. Otherwise the Run fails.

- **Speed:** it saves about 15 s per Run. The first fit in a process falls from 28-33 s to 12-18 s.
- **Quality:** the same as without it. Trustworthiness differs by 0.002 or less and label purity by 0.005 or less, which is within the seed spread. Overlap with plain umap-learn equals the seed baseline (brain10k 0.37, mouse 0.52-0.55, BMMC 0.43-0.46).
- **Stability:** the layout is drawn from the same neighbours that Leiden clustered. On the mouse dataset and brain10k, the cluster arrangement varied less between seeds with it (Procrustes disparity 0.12-0.33 against 0.20-0.70).

Unseeded umap-learn runs with several threads are not reproducible. Two such runs differ as much as two seeds do. Set a seed if you need the same picture again.
