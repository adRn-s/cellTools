# `scCluster --resolution auto` vs resolution 1.0

**Result (negative): auto does not beat the default, so the default stays 1.0. It is merged into master as an opt-in diagnostic only.**

## Method

Label-free, built on the sweep grid (`--resolution-min/max/step`, default 0.2-2.0 step 0.2). At each grid resolution, `--auto-seeds` (5) single Leiden runs with seeds `seed..seed+4` are compared pairwise by ARI. Walking up from the lowest resolution, the choice is the last grid point before the mean pairwise ARI first drops below `--auto-min-ari` (0.9): the finest resolution that is still reproducible. If even the lowest is unstable, the highest mean ARI wins (ties: modularity). The final clustering is a normal run (`--restarts`) at the chosen resolution. The criterion table goes to stderr.

## Setup

Re-run after the SplitMix64 seed derivation (2026-12-20): every row was rebuilt and re-run. SHARE-seq from `data/shareseq/zarr` (`scSpectral` default embedding, QC gates off, exact k=15 graph, labels from the `rna.bc` column of the published cell-type files). BMMC from `data/bmmc` (RNA: `GEX_X_pca`, 50 dims; ATAC: the first 37 columns of `ATAC_lsi_red`, see below), brain10k from `tutorial_work/{rna,atac}.zarr`, all with a fresh exact k=15 graph.

`ATAC_lsi_red` has 39 columns; only columns 38 and 39 contain NaN (8,023 and 36,147 cells), so the first 37 are clean for all 69,249 cells. An earlier re-run that dropped every cell with a NaN (33,102 left) was a workaround, not a data limit. The BMMC ATAC rows are on all 69,249 cells and on 37 dims , so the old ATAC rows (embedding not documented) are only indicative.

kNN graphs with `scNeighbors` (k=15, exact): SHARE-seq brain (3,293 cells, 19 types) and skin (34,774, 23 types), ATAC, `scSpectral` embedding (QC gates off); BMMC (69,249 cells, 22 types) RNA (`GEX_X_pca`) and ATAC (`ATAC_lsi_red`); brain10k RNA and ATAC (no labels, sanity only). `-p 4`, seeds 0/10/20 for 1.0 and auto; tau 0.8 and 0.95 at seed 0. Stability is the mean pairwise ARI between the three seeds' final labels. Script: `cluster_resolution_auto.py` (run it as `python cluster_resolution_auto.py OUT.tsv NAME=STORE:GRAPH:LABELCOL ...`; it needs `scCluster` and `scEval` on PATH); raw table: `cluster_resolution_auto.tsv`. ARI/NMI by `scEval` against `celltype` / `cell_type`.

## Numbers (mean of 3 seeds; auto = tau 0.9)

| dataset | setting | chosen res (per seed) | clusters | ARI | NMI | seed stability | s |
|---|---|---|---|---|---|---|---|
| SHARE brain | 1.0 | 1 | 4.7 | 0.194 | 0.334 | 0.840 | 0.6 |
| | auto | 0.4, 0.8, 0.8 | 2.7 | 0.151 | 0.306 | 0.778 | 1.5 |
| SHARE skin | 1.0 | 1 | 14.0 | 0.341 | 0.497 | 0.919 | 3.8 |
| | auto | 1, 1, 1 | 14.0 | 0.341 | 0.497 | 0.919 | 16.1 |
| BMMC RNA | 1.0 | 1 | 64.3 | 0.187 | 0.466 | 0.980 | 5.2 |
| | auto | 0.6, 2, 0.6 | 64.0 | 0.206 | 0.465 | 0.723 | 29.4 |
| BMMC ATAC | 1.0 | 1 | 69.7 | 0.167 | 0.481 | 0.945 | 5.2 |
| | auto | 0.4, 1.6, 1.8 | 72.0 | 0.177 | 0.483 | 0.648 | 27.6 |
| brain10k RNA | 1.0 | 1 | 30.3 | - | - | 0.775 | 0.8 |
| | auto | 0.2 | 14.3 | - | - | 0.987 | 3.1 |
| brain10k ATAC | 1.0 | 1 | 21.3 | - | - | 0.686 | 0.8 |
| | auto | 0.2 | 7.0 | - | - | 0.987 | 3.1 |

tau sensitivity (seed 0): brain 0.8 -> res 0.8 (3 clusters, ARI 0.164), 0.95 -> res 0.4 (2 clusters, ARI 0.122); skin 1 in both; BMMC RNA 0.8 -> 2.0 (ARI 0.183), 0.95 -> 0.6 (ARI 0.216); BMMC ATAC 0.8 -> 2.0 (ARI 0.158), 0.95 -> 0.4 (ARI 0.211); brain10k 0.2 in both.

## Findings

- ARI against labels: auto is worse on brain (0.151 vs 0.194), equal on skin (same resolution 1 for every seed), and slightly better on BMMC RNA (+0.019) and ATAC (+0.010) with a different resolution per seed (0.4 to 2.0), so the gain is not reproducible. NMI is equal on BMMC (within 0.002) and lower on brain (-0.028).
- Seed stability improves only on unlabelled brain10k, where auto picks the coarse 0.2 (RNA 0.775 -> 0.987, ATAC 0.686 -> 0.987). It falls on SHARE brain (0.778 vs 0.840), BMMC RNA (0.723 vs 0.980) and BMMC ATAC (0.648 vs 0.945); in all three auto picked different resolutions per seed.
- Runtime is 2.5-5.6x the default (50 single runs plus the final one, instead of 10 restarts).
- Stability is not a proxy for the labelled resolution. With a strict tau it favours coarse clusterings (brain: 2 clusters for 19 types at tau 0.95); on BMMC the stability curve is flat near the threshold and the choice jumps between 0.4 and 2.0. The choice depends strongly on tau, which is just another resolution knob.
- Not tried: other criteria (consensus matrix, modularity plateau); the above shows that reproducibility under reseeding carries little information about the resolution that matches cell types.

## Recommendation

Keep `--resolution 1.0` as default. `--resolution auto` is in master as an opt-in diagnostic: its stderr table (clusters, seed ARI, modularity per resolution) shows how reproducible a clustering is, not which resolution matches cell types.
