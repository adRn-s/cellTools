# Doublet tools: what the auto settings choose, and the parameter sweep

Early-QC only: nothing here uses clusters, labels, markers or DE. Data (not committed): brain10k (ATAC and RNA, 10x multiome),
SHARE-seq mix stores (3T3 hg19/mm10, brain, lung, skin, GM3T3, K562). Timings are wall clock on a shared 8-thread box.

## 1. scDoublet-amulet `--min-fragments auto` (`--min-expected-loci 1`)

| dataset | `--min-fragments 500` | `auto`: scored of cells (smallest scored depth) | calls at q <= 0.01 (500 -> auto) |
|---|---|---|---|
| brain10k | 10098 scored | 9902 of 10261 (1634 fragments) | 487 (4.82%) -> 486 (4.91%) |
| SHARE 3T3 hg19 | 1370 | 204 of 2737 (5340) | 0 -> 1 |
| SHARE 3T3 mm10 | 2069 | 417 of 3035 (3591) | 5 -> 0 |

Runtime is the fragment scan: brain10k 103 s (500) vs 104 s (auto); SHARE 3 s either way.

Why the SHARE-seq calls move: the 5 mm10 calls were shallow cells (604-1524 fragments) with 4-6 overlap loci where the null expects
0.007-0.09; they are strong outliers but not cells that "expect >= 1 locus", so auto does not score them. The hg19 call under auto is a
marginal one (9 loci at 5992 fragments, expected 1.4, q = 0.0088) that appears only because only 204 tests are corrected. Sweeping
`--min-expected-loci` (scored cells; calls): hg19 1 (204; 1), 0.3 (392; 0), 0.1 (621; 0), 0.03 (915; 0), 0.01 (1140; 0);
mm10 1 (417; 0), 0.3 (861; 0), 0.1 (1324; 0), 0.03 (1727; 3), 0.01 (1958; 4). The default stays at the integer 500; auto with 1 is opt-in
and `--min-expected-loci` moves the bar.

## 2. Matrix tools `--threshold auto` (fallback) and `--n-neighbors auto`

`--threshold auto` now falls back to the expected-rate cut when there is no valley (stderr note names the rule); `--threshold valley` is
the old strict failure. No valley on: SHARE 3T3 hg19, 3T3 mm10, brain, lung, GM3T3, skin, brain10k ATAC and brain10k RNA (valley exits 1).
Valley found on SHARE K562 (cut 0.258, 2 calls). `--threshold 0.2` on brain10k ATAC still flags 349 cells (unchanged).

`--n-neighbors auto`: grid 0.5/0.7/1/1.4/2 x k0 (k0 = round(0.5 sqrt(n))), held-out AUC of simulated against observed scores,
a k within 0.002 AUC of the best is as good and the closest to k0 wins. Chosen k (k0), calls at the fallback rule, seconds (default k / auto k):

| dataset (scored cells) | k0 | auto k | calls default k | calls auto k | secs |
|---|---|---|---|---|---|
| 3T3 hg19 (938) | 15 | 30 | 26 | 33 | 3 / 4 |
| 3T3 mm10 (1337) | 18 | 36 | 55 | 71 | 3 / 3 |
| brain (1197) | 17 | 34 | 44 | 52 | 3 / 3 |
| lung (1695) | 21 | 42 | 87 | 86 | 4 / 4 |
| GM3T3 (2278) | 24 | 48 | 133 | 120 | 5 / 5 |
| K562 (2062, valley) | 23 | 46 | 2 | 2 | 4 / 5 |
| skin (34205) | 92 | 92 | 1980 | 1980 | 81 / 135 |
| brain10k ATAC (9776) | 49 | 25 | 576 | 559 | 28 / 32 |
| brain10k RNA (10045) | 50 | 35 | 597 | 572 | 15 / 20 |

Caveat: on the datasets with signal (brain10k ATAC AUC 0.89, RNA 0.84) the AUC falls steadily with k, so auto lands on the smaller
edge; on the sparse SHARE-seq sets the AUC is below 0.5 (the simulated doublets look *more* typical than observed cells) and rises
with k, so auto lands on the larger edge. The search is bounded on purpose and the default is unchanged.

## 3. Sweep for `--n-pcs`, `--n-features`, `--sim-ratio` (matrix ATAC, brain10k RNA for pcs and ratio)

Each cell: Jaccard of the flagged set (expected-rate threshold, so the same number of cells is flagged) against the default / held-out
AUC at the default k0 / number flagged. Default column is 30 PCs, 50000 features, ratio 2.


### --n-pcs

| dataset | 10 | 20 | 30 | 50 |
|---|---|---|---|---|
| 3T3_hg19 | 0.0 / 0.437 / 34 | 0.025 / 0.417 / 56 | 1.0 / 0.398 / 26 | 0.057 / 0.393 / 30 |
| 3T3_mm10 | 0.022 / 0.442 / 37 | 0.01 / 0.421 / 46 | 1.0 / 0.400 / 55 | 0.032 / 0.408 / 43 |
| brain | 0.028 / 0.446 / 67 | 0.062 / 0.429 / 58 | 1.0 / 0.453 / 44 | 0.018 / 0.444 / 68 |
| lung | 0.744 / 0.695 / 35 | 0.711 / 0.609 / 32 | 1.0 / 0.548 / 33 | 0.538 / 0.473 / 27 |
| skin | 0.681 / 0.802 / 1997 | 0.751 / 0.792 / 2044 | 1.0 / 0.782 / 1980 | 0.688 / 0.763 / 2044 |
| GM3T3 | 0.227 / 0.740 / 116 | 0.24 / 0.682 / 115 | 1.0 / 0.666 / 133 | 0.16 / 0.618 / 84 |
| K562 | 0.032 / 0.544 / 87 | 0.037 / 0.523 / 123 | 1.0 / 0.516 / 72 | 0.034 / 0.514 / 82 |
| brain10k | 0.661 / 0.907 / 575 | 0.809 / 0.896 / 567 | 1.0 / 0.885 / 576 | 0.731 / 0.873 / 558 |
| brain10k_rna | 0.541 / 0.844 / 571 | 0.649 / 0.840 / 541 | 1.0 / 0.837 / 597 | 0.622 / 0.839 / 569 |

### --n-features

| dataset | 10000 | 25000 | 50000 | 100000 |
|---|---|---|---|---|
| 3T3_hg19 | 0.02 / 0.398 / 25 | 0.015 / 0.395 / 42 | 1.0 / 0.398 / 26 | 0.041 / 0.405 / 25 |
| 3T3_mm10 | 0.008 / 0.402 / 74 | 0.008 / 0.416 / 72 | 1.0 / 0.400 / 55 | 0.074 / 0.427 / 47 |
| brain | 0.027 / 0.426 / 71 | 0.067 / 0.449 / 51 | 1.0 / 0.453 / 44 | 0.064 / 0.446 / 56 |
| lung | 0.769 / 0.434 / 36 | 0.75 / 0.502 / 30 | 1.0 / 0.548 / 33 | 0.622 / 0.570 / 27 |
| skin | 0.229 / 0.622 / 1856 | 0.531 / 0.729 / 2000 | 1.0 / 0.782 / 1980 | 0.689 / 0.804 / 2046 |
| GM3T3 | 0.07 / 0.698 / 113 | 0.175 / 0.687 / 115 | 1.0 / 0.666 / 133 | 0.211 / 0.645 / 114 |
| K562 | 0.007 / 0.449 / 80 | 0.02 / 0.514 / 80 | 1.0 / 0.516 / 72 | 0.068 / 0.490 / 116 |
| brain10k | 0.488 / 0.859 / 552 | 0.75 / 0.885 / 565 | 1.0 / 0.885 / 576 | 0.804 / 0.880 / 586 |

### --sim-ratio

| dataset | 1 | 2 | 4 |
|---|---|---|---|
| 3T3_hg19 | 0.19 / 0.421 / 43 | 1.0 / 0.398 / 26 | 0.324 / 0.365 / 23 |
| 3T3_mm10 | 0.358 / 0.449 / 74 | 1.0 / 0.400 / 55 | 0.338 / 0.385 / 40 |
| brain | 0.333 / 0.441 / 40 | 1.0 / 0.453 / 44 | 0.405 / 0.413 / 67 |
| lung | 0.914 / 0.551 / 34 | 1.0 / 0.548 / 33 | 0.833 / 0.567 / 33 |
| skin | 0.882 / 0.775 / 1982 | 1.0 / 0.782 / 1980 | 0.907 / 0.782 / 2006 |
| GM3T3 | 0.417 / 0.655 / 105 | 1.0 / 0.666 / 133 | 0.481 / 0.662 / 101 |
| K562 | 0.288 / 0.531 / 71 | 1.0 / 0.516 / 72 | 0.357 / 0.496 / 118 |
| brain10k | 0.91 / 0.883 / 574 | 1.0 / 0.885 / 576 | 0.921 / 0.888 / 561 |
| brain10k_rna | 0.863 / 0.828 / 584 | 1.0 / 0.837 / 597 | 0.887 / 0.837 / 590 |

Reading: on the datasets with signal (brain10k, skin, lung, GM3T3) fewer PCs always give a higher AUC (brain10k 0.907 at 10 vs 0.873 at
50; skin 0.802 vs 0.763; lung 0.695 vs 0.473), the same direction everywhere, which is a property of the metric (low-dimensional
neighbourhoods separate simulated sums more easily) and not a dataset-dependent optimum, so `--n-pcs` keeps its default of 30.
`--n-features`: the direction is mixed but the gains are small (skin +0.02 and lung +0.02 at 100000, GM3T3 -0.02, brain10k flat from
25000 to 50000), so 50000 stays. `--sim-ratio`: the AUC is flat (brain10k 0.883/0.885/0.888, skin 0.775/0.782/0.782 for 1/2/4) and flagged
sets agree at Jaccard 0.83-0.92 where there is signal, so 2 stays. On the SHARE-seq sets with no signal (AUC < 0.5: 3T3, brain, K562)
the flagged sets share almost nothing between any two settings (Jaccard 0.0-0.4), so there is nothing a sweep can tune.
