# scSpectral `--n-features`: fixed 50000 vs `auto`

`--n-features auto[:F]` (features detected in at least a fraction F, default 0.005, of the cells passing QC, clamped to 10000-1000000; the same rule as `scDoublet-atac`) is opt-in in `scSpectral`; the default stays 50000. Script: `spectral_n_features.py`; raw rows: `spectral_n_features.tsv`. `-p 4` on shared deep19; wall-clock seconds, so timings are indicative.

Data: ArchR cell lines Low (8,197 cells) and High (13,753), 5 kb tiles, hg19; HAEC lane 3 (6,253 of 6,582 cells have >= 1000 counts), 5 kb tiles; SHARE-seq mouse brain (peaks, 1,197 of 3,293 cells reach 1000 counts); brain10k (whole genome 5 kb tiles, 9,604 of 10,261 cells pass the default QC gate). The count stores have no TSS data: `n_fragments` is the `X` row sum and `TSS_enrichment` a constant 10, so the default gate (1000 / 5) keeps the cells above. Cells kept are identical for every setting (the gate does not depend on the features).

Embedding quality, on labelled cells: leave-one-out kNN accuracy (k = 15, components 2-50) and ARI of KMeans (k = number of labels) on the embedding. Labels: ArchR demuxlet singlet cell line (10), SHARE-seq brain cell type (19), brain10k Azimuth broad type (8). Doublets: `scDoublet-atac` (all other settings default) average precision against demuxlet SNG/DBL.

## Features chosen, runtime, quality

| dataset | setting | features | scSpectral s | kNN acc | ARI |
|---|---|---|---|---|---|
| ArchR Low | 50000 | 50000 | 16 | 0.9987 | 0.941 |
| | auto | 362,561 | 81 | 0.9963 | 0.955 |
| | auto:0.02 | 67,336 | 22 | 0.9987 | 0.939 |
| ArchR High | 50000 | 50000 | 36 | 0.9979 | 0.941 |
| | auto | 436,290 | 175 | 0.9955 | 0.936 |
| | auto:0.02 | 86,038 | 49 | 0.9977 | 0.959 |
| SHARE brain | 50000 | 50000 | 2 | 0.353 | 0.154 |
| | auto | 105,484 | 3 | 0.455 | 0.194 |
| | auto:0.02 | 13,404 | 1 | 0.189 | 0.068 |
| brain10k | 50000 | 50000 | 50 | 0.930 | 0.384 |
| | auto | 548,853 | 290 | 0.929 | 0.576 |
| | auto:0.02 | 251,629 | 210 | 0.932 | 0.382 |

(`auto:0.001` is in the TSV: 548k-563k features on the 5 kb stores, 329k on SHARE, runtime like `auto`, quality like `auto`.)

## scDoublet-atac average precision

| dataset | 50000 | auto (features) | auto:0.02 | auto s vs 50000 s |
|---|---|---|---|---|
| ArchR Low | 0.767 | 0.758 (362,561) | 0.764 | 60 vs 27 |
| ArchR High | 0.806 | 0.793 (436,290) | 0.801 | 109 vs 39 |
| HAEC lane 3 | 0.441 | 0.454 (388,405) | 0.452 | 74 vs 29 |

## Reading

- On 5 kb tile stores `auto` (F = 0.005) keeps 360k-550k of the 600k tiles, so it is close to "all tiles": 4-6x the runtime of 50000 on every store.
- The gain is not consistent. kNN accuracy on ArchR is 0.002-0.003 lower, doublet AP 0.009-0.013 lower on ArchR and 0.013 higher on HAEC. The ARI gains (brain10k +0.19) come from KMeans on 8 labels and are not matched by kNN accuracy (0.930 vs 0.929), so they say more about where KMeans splits a continuum than about the embedding. Only SHARE brain (peak matrix, 1,197 cells) gains clearly (kNN 0.35 to 0.46), and there `auto:0.001` does best (0.54), i.e. that dataset wants more features than the default fraction.
- A larger F (`auto:0.02`) costs 1.2-1.4x on the tile stores, matches 50000 on the ArchR stores and brain10k, and is bad on SHARE brain (13k features).

## Recommendation

Keep 50000 as the default. `auto` is a sound way to scale the feature count with the matrix, but on 5 kb tile data it is not better than 50000 in quality and costs 4-6x. Use `auto` for sparse peak matrices of a few thousand cells, where a fixed 50000 under-selects. One run per setting, seed 0, single embedding: differences below about 0.01 are within what a seed change would move.
