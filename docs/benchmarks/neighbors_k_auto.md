# `-k auto` for scNeighbors and scWNN: k = 15 against Scrublet's rule

`-k auto` = round(0.5 sqrt(n_cells)), at least 5 (the k0 of `scDoublet --n-neighbors auto`; the log-loss grid of the doublet tools needs
simulated-vs-observed labels and has no meaning for a plain graph). Raw numbers: `neighbors_k_auto.tsv`; driver `bench_neighbors_k.py`;
store preparation `prep_neighbors_k/`. All runs `-p 4`, exact kNN, wall seconds on a shared server (deep19).

Datasets (labels = reference cell types): BMMC multiome (69249 cells, 22 types; `GEX_X_pca` and `ATAC_lsi_red` as the two embeddings),
brain10k (8266 cells with a confident Azimuth coarse label, 8 types; own scRNA PCA and scSpectral), SHARE-seq brain (2442 QC-passing
cells, 19 types) and skin (34774 cells, 23 types), ATAC only (scSpectral, 30 components). Metrics: kNN purity (fraction of non-self
neighbours with the cell's label; cell-weighted, macro over labels in the table), Leiden (`scCluster`, resolution 1, 1 restart) ARI/NMI
against the labels (mean of seeds 0-2), clusters, and seed stability (mean pairwise ARI between the 3 seeds). HAEC lane 3 was not used: its
only labels are donors, not cell types.

## k = 15 against auto

| dataset | auto k | purity 15 / auto | macro purity 15 / auto | ARI 15 / auto | NMI 15 / auto | clusters 15 / auto | seed ARI 15 / auto | graph s 15 / auto |
|---|---|---|---|---|---|---|---|---|
| bmmc RNA | 132 | 0.798 / 0.668 | 0.778 / 0.576 | 0.198 / 0.208 | 0.467 / 0.443 | 62.7 / 43.7 | 0.895 / 0.957 | 101.8 / 99.3 |
| bmmc ATAC | 91 | 0.391 / 0.347 | 0.328 / 0.264 | 0.032 / 0.031 | 0.355 / 0.333 | 45.7 / 38.7 | 0.996 / 0.996 | 14.8 / 19.6 |
| bmmc WNN | 91 | 0.903 / 0.851 | 0.851 / 0.702 | 0.289 / 0.289 | 0.624 / 0.606 | 50.0 / 41.3 | 0.963 / 0.966 | 66.1 / 77.2 |
| brain10k RNA | 45 | 0.973 / 0.967 | 0.757 / 0.697 | 0.232 / 0.244 | 0.555 / 0.565 | 28.3 / 24.7 | 0.793 / 0.762 | 1.7 / 2.0 |
| brain10k ATAC | 45 | 0.962 / 0.957 | 0.687 / 0.651 | 0.229 / 0.247 | 0.545 / 0.561 | 19.3 / 16.3 | 0.778 / 0.727 | 2.0 / 1.9 |
| brain10k WNN | 45 | 0.974 / 0.969 | 0.764 / 0.699 | 0.221 / 0.278 | 0.546 / 0.587 | 30.7 / 18.7 | 0.604 / 0.648 | 6.0 / 8.0 |
| SHARE brain ATAC | 25 | 0.280 / 0.267 | 0.230 / 0.217 | 0.242 / 0.244 | 0.374 / 0.380 | 6.3 / 5.7 | 0.775 / 0.841 | 0.2 / 0.2 |
| SHARE skin ATAC | 93 | 0.584 / 0.554 | 0.507 / 0.450 | 0.347 / 0.341 | 0.498 / 0.495 | 14.3 / 14.0 | 0.929 / 0.904 | 12.6 / 19.2 |

`graph s` is the wall time of the whole scNeighbors / scWNN process (opening and writing the store included; the store copy before the run is not), measured once per setting on a shared, loaded server, so differences of a few seconds are noise.

## Reading

* **kNN purity falls with k everywhere** (k = 5 is best on all eight sets), and auto loses 0.005-0.13 cell-weighted and 0.04-0.21 macro
  purity against k = 15. Larger k mixes rare types into big neighbours: macro purity drops most on bmmc RNA (0.78 -> 0.58).
* **Leiden ARI barely moves**: the changes are +0.01 to +0.06 on four sets, 0 on bmmc ATAC/WNN, -0.005 on skin, and NMI goes down on
  bmmc (-0.02) and up by 0.01-0.04 elsewhere. Most of it is the cluster count: at a fixed resolution 1 a larger k gives fewer
  clusters (bmmc RNA 63 -> 44, brain10k WNN 31 -> 19), which helps ARI against few big types and hurts purity. The best-of-three-resolutions
  ARI column (`ari_best_res`) is as noisy (brain10k ATAC 0.49 -> 0.79, but 0.80 at k = 100 and 0.63 at k = 10): a single seed at three
  resolutions does not separate the k effect from Leiden noise.
* **Seed stability** is mixed (+0.06 bmmc RNA, +0.07 SHARE brain, +0.04 brain10k WNN; -0.05 brain10k ATAC/RNA, -0.03 skin); no trend.
* **Runtime** (single timing per setting, shared server): the graph tool is slower with auto on four of eight sets: +30% (bmmc ATAC), +17% (bmmc WNN),
  +50% (skin), +33% (brain10k WNN); the rest are within noise. bmmc RNA takes about 100 s at every k, so there the time is not the kNN. The Leiden
  time on the denser graph was not measured.
* bmmc ATAC (`ATAC_lsi_red`) gives ARI 0.03 at every k: the embedding carries batch/site structure, not cell types, so it says nothing about k.

## Verdict

The numbers do not justify changing the default: auto is neutral to slightly better on ARI/NMI of coarse Leiden clusters but consistently worse
on neighbourhood purity, slower, and k is not what limits any of these sets. The default stays 15. `-k auto` is kept as an opt-in for users who
want the Scrublet-sized neighbourhood for coarse structure (large k gives smoother, fewer-cluster graphs); `-k 30-50` would be a fairer
compromise to test if a larger default is ever wanted (ARI at k = 30 or 50 is within 0.01 of the best k on 6 of 8 sets; not on brain10k RNA and WNN, where k = 100 is best; NMI on bmmc is best at k = 5).
The code is merged into master with the default unchanged.

## Caveats

* ARI/NMI are from Leiden at resolution 1 and 3 seeds; the best-of-three-resolutions column used one seed. Neither separates the effect of k from the
  change in cluster count and Leiden noise.
* "Seed stability" is the stability of Leiden across seeds; the exact kNN graph itself is deterministic, so graph stability across seeds was not a separate measure.
* Timings are single runs on a loaded shared server (deep19), wall time of the whole process.
* ARI, NMI and purity were computed with scikit-learn / numpy in `bench_neighbors_k.py`, not with `scEval`, and were not cross-checked against it.
* brain10k uses only the 8266 cells with a confident Azimuth coarse label (8 types); HAEC lane 3 (donor labels only) and the other SHARE-seq samples were not used.
* The bmmc ATAC embedding gives ARI of about 0.03 at every k and says nothing about k.
* Reference labels are coarse and partly RNA-derived (SHARE-seq labels come from RNA), which favours smoother graphs and low-resolution clusterings.
