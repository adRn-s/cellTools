# `scCluster --resolution auto` vs resolution 1.0

**Result (negative): auto does not beat the default, so the default stays 1.0. It is merged into master as an opt-in diagnostic only.**

## Method

Label-free, built on the sweep grid (`--resolution-min/max/step`, default 0.2-2.0 step 0.2). At each grid resolution, `--auto-seeds` (5) single Leiden runs with seeds `seed..seed+4` are compared pairwise by ARI. Walking up from the lowest resolution, the choice is the last grid point before the mean pairwise ARI first drops below `--auto-min-ari` (0.9): the finest resolution that is still reproducible. If even the lowest is unstable, the highest mean ARI wins (ties: modularity). The final clustering is a normal run (`--restarts`) at the chosen resolution. The criterion table goes to stderr.

## Setup

Re-run status after the SplitMix64 seed derivation (2026-12-20): the two SHARE-seq rows were rebuilt from `data/shareseq/zarr` (`scSpectral` default embedding, QC gates off, exact k=15 graph, labels from the `rna.bc` column of the published cell-type files) and re-run. The BMMC and brain10k rows below are from the earlier run. A new BMMC RNA run gave: 1.0 ARI 0.187, stability 0.980; auto ARI 0.206, stability 0.723 (same conclusion). BMMC ATAC could not be repeated on all 69,249 cells (`ATAC_lsi_red` is NaN for 36,147).

kNN graphs with `scNeighbors` (k=15, exact): SHARE-seq brain (3,293 cells, 19 types) and skin (34,774, 23 types), ATAC, `scSpectral` embedding (QC gates off); BMMC (69,249 cells, 22 types) RNA (`GEX_X_pca`) and ATAC (`ATAC_lsi_red`); brain10k RNA and ATAC (no labels, sanity only). `-p 4`, seeds 0/10/20 for 1.0 and auto; tau 0.8 and 0.95 at seed 0. Stability is the mean pairwise ARI between the three seeds' final labels. Script: `cluster_resolution_auto.py` (run it as `python cluster_resolution_auto.py OUT.tsv NAME=STORE:GRAPH:LABELCOL ...`; it needs `scCluster` and `scEval` on PATH); raw table: `cluster_resolution_auto.tsv`. ARI/NMI by `scEval` against `celltype` / `cell_type`.

## Numbers (mean of 3 seeds; auto = tau 0.9)

| dataset | setting | chosen res (per seed) | clusters | ARI | NMI | seed stability | s |
|---|---|---|---|---|---|---|---|
| SHARE brain | 1.0 | 1 | 4.7 | 0.194 | 0.334 | 0.840 | 0.6 |
| | auto | 0.4, 0.8, 0.8 | 2.7 | 0.151 | 0.306 | 0.778 | 1.5 |
| SHARE skin | 1.0 | 1 | 14.0 | 0.341 | 0.497 | 0.919 | 3.8 |
| | auto | 1, 1, 1 | 14.0 | 0.341 | 0.497 | 0.919 | 16.1 |
| BMMC RNA | 1.0 | 1 | 63.3 | 0.194 | 0.468 | 0.956 | 5.7 |
| | auto | 2, 2, 0.6 | 76.7 | 0.195 | 0.486 | 0.713 | 31.4 |
| BMMC ATAC | 1.0 | 1 | 44.0 | 0.276 | 0.586 | 0.922 | 4.9 |
| | auto | 2, 2, 2 | 61.0 | 0.233 | 0.598 | 0.919 | 23.6 |
| brain10k RNA | 1.0 | 1 | 29.0 | - | - | 0.859 | 1.0 |
| | auto | 0.2 | 13.3 | - | - | 0.901 | 3.6 |
| brain10k ATAC | 1.0 | 1 | 20.0 | - | - | 0.673 | 1.0 |
| | auto | 0.4 | 10.0 | - | - | 0.991 | 3.8 |

tau sensitivity (seed 0): brain 0.8 -> res 0.8 (3 clusters, ARI 0.164), 0.95 -> res 0.4 (2 clusters, ARI 0.122); skin 1 in both; BMMC RNA 0.8 -> 2.0 (ARI 0.185), 0.95 -> 0.6 (ARI 0.215); BMMC ATAC 2.0 in both.

## Findings

- ARI against labels: auto is worse on brain (0.151 vs 0.194) and BMMC ATAC (0.233 vs 0.276), equal on skin (same resolution 1 for every seed) and BMMC RNA (+0.001). NMI is mixed (BMMC +0.012 to +0.018, brain -0.028).
- Seed stability improves only where auto picks a coarser resolution on unlabelled data (brain10k), and falls on SHARE brain (0.778 vs 0.840) and BMMC RNA (0.713 vs 0.956); in both auto picked different resolutions per seed.
- Runtime is 2.6-5.5x the default (50 single runs plus the final one, instead of 10 restarts).
- Stability is not a proxy for the labelled resolution. With a strict tau it favours coarse clusterings (brain: 2 clusters for 19 types at tau 0.95); when everything is stable (BMMC, ARI above 0.9 at every grid point) it runs to the top of the grid. The choice depends strongly on tau, which is just another resolution knob.
- Not tried: other criteria (consensus matrix, modularity plateau); the above shows that reproducibility under reseeding carries little information about the resolution that matches cell types.

## Recommendation

Keep `--resolution 1.0` as default. `--resolution auto` is in master as an opt-in diagnostic: its stderr table (clusters, seed ARI, modularity per resolution) shows how reproducible a clustering is, not which resolution matches cell types.
