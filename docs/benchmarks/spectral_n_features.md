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

# Follow-up: a ceiling on `auto` (`auto[:F][,max=N]`)

`--n-features auto[:F][,max=N]` (opt-in, both `scSpectral` and `scDoublet-atac`; one parser and one selection code path) takes the detection rule above and lowers the result to N when it is larger. The chosen value and the rule go to stderr, e.g. `scSpectral: --n-features auto,max=100000: 100000 features, the ceiling max=100000 applied (>= 0.50% rule gave 548853) over the 9604 cells passing QC`, or `...; ceiling max=N not reached`. Without `,max=` nothing changes, and the default stays 50000. Raw rows: `spectral_n_features_cap.tsv` (3 seeds, 0-2, for every setting; the seed drives the randomised SVD and, for scDoublet-atac, the doublet simulation). Same script, datasets, gate and metrics as above; the three seeds ran side by side at `-p 4` each on deep19, so seconds are indicative. Added: SHARE-seq skin (34,166 of 34,774 cells reach 1000 counts, 344,592 peaks, 23 labelled cell types). Tables are means of 3 seeds.

Features of the stores: the 5 kb tile stores have 607k-609k uniform 5000 bp features; the SHARE peak matrices have 428k (brain, 500 bp) and 345k (skin, 301 bp) features. The total feature count alone does not separate the two kinds; the feature width does.

## scSpectral: features, seconds, kNN accuracy, ARI (mean over 3 seeds)

| dataset | setting | features | s | kNN acc | ARI |
|---|---|---|---|---|---|
| ArchR Low | 50000 | 50,000 | 19 | 0.9985 | 0.948 |
| | max=100000 | 100,000 | 26 | 0.9981 | 0.952 |
| | max=150000 | 150,000 | 43 | 0.9979 | 0.948 |
| | max=200000 | 200,000 | 58 | 0.9972 | 0.946 |
| | auto | 362,561 | 80 | 0.9963 | 0.955 |
| ArchR High | 50000 | 50,000 | 34 | 0.9979 | 0.957 |
| | max=100000 | 100,000 | 50 | 0.9976 | 0.972 |
| | max=150000 | 150,000 | 82 | 0.9971 | 0.956 |
| | max=200000 | 200,000 | 111 | 0.9969 | 0.965 |
| | auto | 436,290 | 169 | 0.9954 | 0.936 |
| HAEC lane 3 (no labels) | 50000 | 50,000 | 18 | | |
| | max=100000 / 150000 / 200000 | 100k / 150k / 200k | 28 / 44 / 59 | | |
| | auto | 388,405 | 84 | | |
| brain10k | 50000 | 50,000 | 51 | 0.9299 | 0.383 |
| | max=100000 | 100,000 | 73 | 0.9302 | 0.686 |
| | max=150000 | 150,000 | 118 | 0.9311 | 0.687 |
| | max=200000 | 200,000 | 156 | 0.9316 | 0.685 |
| | auto | 548,853 | 279 | 0.9291 | 0.576 |
| SHARE brain (peaks) | 50000 | 50,000 | 1.6 | 0.356 | 0.151 |
| | max=100000 | 100,000 | 2.1 | 0.458 | 0.193 |
| | max=150000 / 200000 / auto | 105,484 | 2.1 | 0.4595 | 0.197 |
| SHARE skin (peaks) | 50000 | 50,000 | 66 | 0.7034 | 0.285 |
| | max=100000 | 100,000 | 88 | 0.7361 | 0.299 |
| | max=150000 | 150,000 | 123 | 0.7484 | 0.318 |
| | max=200000 / auto | 169,851 | 137-143 | 0.7519 | 0.324 |

Standard deviation over seeds of kNN accuracy: 0.0000-0.0003 on the tile stores, 0.001 on skin, 0.003-0.009 on SHARE brain (1,197 cells).

Peak matrices only, smaller and larger F (not capped):

| dataset | setting | features | s | kNN acc | ARI |
|---|---|---|---|---|---|
| SHARE brain | auto:0.02 / auto:0.01 / auto / auto:0.001 | 13,404 / 35,424 / 105,484 / 328,707 | 0.9 / 1.7 / 2.0 / 5.8 | 0.185 / 0.302 / 0.4595 / 0.534 | 0.066 / 0.108 / 0.197 / 0.249 |
| SHARE skin | auto:0.02 / auto:0.01 / auto / auto:0.001 | 50,679 / 98,631 / 169,851 / 321,792 | 71 / 90 / 137 / 175 | 0.704 / 0.735 / 0.752 / 0.763 | 0.288 / 0.307 / 0.324 / 0.332 |

`auto:0.02` on the tile stores (3 seeds): 67k / 86k / 252k features, kNN 0.9986 / 0.9977 / 0.9315 (ArchR Low / High / brain10k), 23 / 43 / 190 s.

## scDoublet-atac average precision (mean of 3 seeds; seconds in brackets)

| dataset | 50000 | max=100000 | max=150000 | max=200000 | auto | auto:0.02 |
|---|---|---|---|---|---|---|
| ArchR Low | 0.764 (24) | 0.757 (32) | 0.760 (38) | 0.758 (42) | 0.759 (57) | 0.761 (27) |
| ArchR High | 0.806 (40) | 0.801 (52) | 0.800 (64) | 0.798 (77) | 0.792 (107) | 0.801 (51) |
| HAEC lane 3 | 0.441 (31) | 0.454 (41) | 0.455 (48) | 0.457 (53) | 0.456 (75) | 0.453 (45) |

Seed standard deviation of AP: 0.001-0.010.

## Reading

- On tile stores the ceiling removes the cost of `auto` and nothing else: `max=100000` runs in 1.3-1.5x the time of 50000 (auto: 4-6x), and kNN accuracy stays within 0.0005 of 50000 on ArchR and brain10k (the seed spread is 0.0003 or less). More tiles do not help the ArchR embeddings: kNN accuracy falls monotonically from 0.9985 (50k) to 0.9963 (362k) on Low and 0.9979 to 0.9954 on High. brain10k gains 0.002 from 50k to 200k, and falls back at all 549k.
- The brain10k ARI (0.383 at 50000, 0.686 at every cap from 100k, 0.576 for `auto`, 0.38 or 0.68 by seed for `auto:0.02`) is a KMeans split of a continuum flipping between two solutions, not an embedding difference; kNN accuracy is the same. Do not read it as a gain.
- Doublet AP: capped settings are 0.005-0.008 below 50000 on ArchR (about one seed sd) and 0.012-0.016 above on HAEC; no setting is consistently better. `auto` is the worst on High (0.792).
- On peak matrices more features keep helping, and the gain is large against 50000: SHARE brain kNN 0.356 to 0.4595 (the whole 105k of `auto`), skin 0.703 to 0.736 (100k), 0.752 (170k, `auto`), 0.763 (322k, `auto:0.001`). A ceiling of 100000 keeps most of that (all of it on brain, where `auto` itself selects 105k, and 0.736 of 0.752 on skin); 150000 keeps 0.748 on skin and costs 1.4x more than 100000.
- So the best rule is by matrix type: tiles want about 100k or fewer, peaks want the uncapped `auto` (or a smaller F). The type is the feature width (uniform 5000 bp vs 300-500 bp), not the feature count (428k peaks vs 607k tiles), and the width is not stored in a way every store carries. This follow-up does not hard-code a detector: the type is known to the user, who picks the setting.

## Recommendation

- Default stays 50000; `auto` unchanged.
- Tile stores (5 kb): `--n-features auto,max=100000` if you want the matrix-scaled value with a bounded cost (1.3-1.5x of 50000); there is no quality reason to go above it, and 50000 is as good. `auto` uncapped is not worth 4-6x.
- Peak matrices: `--n-features auto` (uncapped; at most 170k features on skin, 105k on brain), or `auto:0.001` when the cells are few and shallow and runtime is not a concern (SHARE brain 0.534, skin 0.763).
- If one string must serve both kinds: `auto,max=100000` (tiles as 50000; peaks keep brain fully and 0.736 of 0.752 on skin). `auto,max=200000` only adds cost on tiles.
- Not done: automatic peak-vs-tile detection by feature width; the numbers above (cap 100k for tiles, no cap for peaks) are what such a rule would use. Caveats: three seeds, one matrix of each kind per size class, timings under three concurrent runs.
