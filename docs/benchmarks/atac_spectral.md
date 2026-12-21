# cellSpectral-atac: features, iterations and components

This note helps you choose three options of `cellSpectral-atac`: `--n-features`, `--iters` and `--n-comps`.
For most data the defaults (50000 features, 100 iterations, 50 components) are the right choice.

## Datasets

ArchR cell lines Low (8,197 cells) and High (13,753), 5 kb tiles, with demuxlet cell-line labels. HAEC, 5 kb tiles, no labels.
brain10k as 5 kb tiles and as peaks, with Azimuth labels. SHARE-seq mouse brain (1,197 cells that pass QC) and skin (34,166), peak matrices, with the published cell types.
Quality is leave-one-out kNN accuracy of the labels (k = 15) and the ARI of Leiden clusters against the labels.
Seed overlap is the mean share of each cell's 15 nearest neighbours that two seeds agree on (1.0 = the same graph).
Timings come from a shared 128-core server, so read them as ratios, not absolute seconds.

## Number of features

`--n-features` is a number (default 50000) or `auto[:F][,max=N]`. `auto` keeps the features detected in at least the fraction F (default 0.005) of the cells that pass QC, clamped to 10000-1000000. `,max=N` lowers the result to N. The chosen value is printed to stderr. `cellDoublet-atac` uses the same rule.

Mean of 3 seeds, kNN accuracy (seconds):

| dataset | 50000 | `auto,max=100000` | `auto` (features) |
|---|---|---|---|
| ArchR Low, tiles | 0.9985 (19) | 0.9981 (26) | 0.9963 (80; 362,561) |
| ArchR High, tiles | 0.9979 (34) | 0.9976 (50) | 0.9954 (169; 436,290) |
| brain10k, tiles | 0.9299 (51) | 0.9302 (73) | 0.9291 (279; 548,853) |
| SHARE-seq brain, peaks | 0.356 (1.6) | 0.458 (2.1) | 0.4595 (2.1; 105,484) |
| SHARE-seq skin, peaks | 0.7034 (66) | 0.7361 (88) | 0.7519 (137-143; 169,851) |

- **5 kb tiles:** keep 50000. Uncapped `auto` keeps most tiles, costs 4-6x the runtime and is not better. `auto,max=100000` costs 1.3-1.5x and matches 50000.
- **Peak matrices:** use `auto`. More features keep helping. With few, shallow cells, `auto:0.001` does even better (SHARE-seq brain 0.534, skin 0.763) at more cost.
- **One setting for both kinds:** `auto,max=100000`.
- **Doublets:** no setting was consistently better for `cellDoublet-atac`. Average precision against demuxlet moved by 0.016 or less on ArchR and HAEC.

## Iterations

`--iters` (default 100) sets the number of block subspace iterations. The leading ~10 components settle within 30 iterations. The trailing ones sit on a flat eigenvalue bulk and need more, and they decide the kNN graph. Time is linear in `--iters`. Memory does not change. 16 threads, 3 seeds:

| dataset (cells) | seconds at 30 / 100 / 400 | seed overlap at 30 / 100 / 400 | Leiden ARI vs labels at 30 / 100 / 400 |
|---|---|---|---|
| SHARE-seq skin (34,205) | 32 / 90 / 347 | 0.374 / 0.704 / 0.994 | 0.345 / 0.344 / 0.340 |
| brain10k peaks (9,716) | 15.5 / 41 / 157 | 0.837 / 0.999 / 1.000 | 0.173 / 0.166 / 0.157 |
| ArchR High (13,753) | 14.7 / 38.5 / 147 | 0.906 / 0.998 / 1.000 | 0.938 / 0.938 / 0.938 |
| SHARE-seq brain (1,197) | 1.25 / 2.65 / 9.5 | 0.669 / 0.976 / 1.000 | 0.164 / 0.168 / 0.156 |

More iterations make the neighbour graph reproducible across seeds. They do not improve agreement with the labels.
Keep 100 unless you need the same neighbours for every seed on a large, shallow peak matrix such as SHARE-seq skin. There, 200 iterations give an overlap of 0.925 and 400 give 0.994.

## Number of components

`--n-comps` (default 50) has no `auto` rule. Fewer components make the graph stable across seeds, but clusters lose agreement with the labels.
We tested elbow and asymptote rules (k = the component count they chose) against 50 components, 5 seeds, 30 iterations:

| dataset | Leiden ARI at 50 / asymptote k / 2k | seed overlap at 50 / k / 2k |
|---|---|---|
| ArchR High | 0.938 / 0.827 (12) / 0.934 (23) | 0.903 / 1.000 / 1.000 |
| ArchR Low | 0.939 / 0.627 (11) / 0.719 (21) | 0.730 / 1.000 / 0.998 |
| brain10k tiles | 0.140 / 0.103 (9) / 0.113 (17) | 0.832 / 1.000 / 1.000 |
| brain10k peaks | 0.173 / 0.110 (8) / 0.126 (15) | 0.836 / 1.000 / 1.000 |
| SHARE-seq brain | 0.159 / 0.181 (5) / 0.176 (9) | 0.667 / 0.999 / 0.983 |
| SHARE-seq skin | 0.344 / 0.304 (10) / 0.337 (19) | 0.376 / 1.000 / 0.960 |

Keep 50. On ArchR Low, Leiden needs the trailing components to separate the cell lines. The elbow rule (3-6 components) was worse on every dataset.
To make neighbours reproducible, raise `--iters` instead of lowering `--n-comps`.
