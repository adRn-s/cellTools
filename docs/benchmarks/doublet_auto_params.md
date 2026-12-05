# Doublet tools: what the auto settings choose, and the parameter sweep

Early-QC only: nothing here uses clusters, labels, markers or DE. Data (not committed): brain10k (ATAC and RNA, 10x multiome),
SHARE-seq mix stores (3T3 hg19/mm10, brain, lung, skin, GM3T3, K562). Timings are wall clock on a shared 8-thread box.

This file is a log: sections 1-4 describe the state when they were written, and section 5 onwards changes it. Current state: the autos
are the defaults, the ATAC and RNA tools both use `--n-pcs auto-ensemble` (5c, 5f), and `--n-neighbors auto` uses the wider grid and
`--k-criterion` of the README. Where an earlier section says "opt-in", "unchanged" or `auto-asymptote` is the default, it is superseded
by section 5. ArchR cell-line data (GSE162690) is hg19, not hg38. The ArchR counts in section 4 are on the 500 bp store; the cell cut-off
is not recorded there (`doublet_validation.md` uses 5 kb tiles and >= 3000 fragments, so cell counts and AUC differ).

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

`--n-neighbors auto` (first version; later widened to 0.18-4 x k0 with `--k-criterion`, see section 4; this is the table of the narrow grid): grid 0.5/0.7/1/1.4/2 x k0 (k0 = round(0.5 sqrt(n))), held-out AUC of simulated against observed scores,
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
with k, so auto lands on the larger edge. The search is bounded on purpose (at the time the default was unchanged; `auto` is the default since section 5).

## 3. First sweep (superseded by section 4)

This sweep judged the settings by the held-out AUC at the default k, which turned out to be a biased yardstick (it rises monotonically with fewer PCs, whatever the data). Section 4 repeats the exercise against real doublet labels and reverses the conclusions for `--n-pcs` and `--n-features`.

### 3a. Sweep for `--n-pcs`, `--n-features`, `--sim-ratio` (matrix ATAC, brain10k RNA for pcs and ratio)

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


## 4. Benchmark with real doublet labels (demuxlet), and the heuristics it selected

Labels are used to score the output only, never by the tools (early QC only: no clustering, markers or DE). Cells are the singlet (SNG)
and doublet (DBL) calls of demuxlet genotype demultiplexing; ambiguous calls are ignored. Demuxlet sees only genotype-heterotypic
doublets, so recall against it has a ceiling and the numbers are for comparing settings, not absolute accuracy.
Metric: average precision (AP) and ROC-AUC of `doublet_score` for DBL against SNG over the scored, labelled cells.

| store | source | scored, labelled cells | doublets |
|---|---|---|---|
| `high` | GSE162690 cell-line mix, high loading (tiles, 500 bp, hg19) | 22477 | 28.2% |
| `low` | GSE162690 cell-line mix, low loading | 13987 | 20.3% |
| `haec` | haec_multiome lane 3 (pooled donors; ATAC tiles, RNA store) | 6355 | 34.7% |

Not used: `bmmc` (processed h5ad, no labels and no fragments), `dogma` (no genotype labels, fragments need indexing first). The SHARE-seq
species mixes could provide cross-species labels (barcodes in both the hg19 and mm10 sets) but were not folded in here.
Everything below is `scDoublet-atac` unless stated; baseline = `--n-pcs 30 --n-neighbors` default k0 `--sim-ratio 2 --n-features 50000`.

### `--n-pcs`: read the scree like an elbow plot

AP by fixed PC count and by rule (components kept in brackets). `auto-asymptote:TAU` keeps the PCs above the point where the singular
values come within TAU (default 0.1) of the plateau height; `auto-elbow` is the chord elbow. Both fit 50 components and keep at least 3.

| store | 10 | 20 | 30 | 50 | auto-elbow | asymptote 0.05 | asymptote 0.1 | asymptote 0.2 |
|---|---|---|---|---|---|---|---|---|
| haec | 0.390 | 0.391 | 0.387 | 0.366 | 0.402 (5) | 0.402 (5) | 0.399 (4) | 0.383 (3) |
| high | 0.773 | 0.727 | 0.703 | 0.676 | 0.756 (12) | 0.763 (11) | 0.773 (10) | 0.773 (9) |
| low | 0.739 | 0.701 | 0.686 | 0.668 | 0.749 (9) | 0.749 (9) | 0.749 (9) | 0.746 (6) |

The cell-line mixes want few PCs, a tissue would want more: the rule follows. `auto-asymptote` (TAU 0.1) is within 0.003 AP of the best
fixed count on all three and picks 4-10 where 30 is 0.02-0.07 AP worse. Chosen on unlabelled stores: brain10k peaks 7, SHARE lung 4,
brain 4, skin 11, 3T3 hg19 16, 3T3 mm10 35, GM3T3 and K562 3 (the plateau follows a dominant first component there; the floor of 3 keeps a
one-dimensional space from happening: 1 PC flagged 8 of 2278 GM3T3 cells instead of 133).
Doublets leave the singlet subspace along extra dimensions, so on a very short scree (the two-population unit-test store) the rule
underfits a little: recall of planted doublets at a 7% cut is 0.63 at 3 PCs against 0.97 at 10.

### `--n-neighbors auto`: criterion

Fixed k (0.25 to 4 x k0) against the criteria, with `--n-pcs auto-asymptote` and the first grid (0.25-4 x k0), AP:

| store | fixed k: 0.25 / 0.5 / 1 / 2 / 4 x k0 | auc | logloss | aic | bic |
|---|---|---|---|---|---|
| haec (k0 40) | 0.385 / 0.392 / 0.399 / 0.405 / 0.401 | k=56: 0.401 | k=56: 0.401 | k=56: 0.401 | k=160: 0.401 |
| high (k0 75) | 0.805 / 0.796 / 0.773 / 0.726 / 0.647 | k=26: 0.803 | k=19: 0.805 | k=19: 0.805 | k=53: 0.786 |
| low (k0 59) | 0.777 / 0.771 / 0.749 / 0.707 / 0.635 | k=21: 0.775 | k=15: 0.777 | k=15: 0.777 | k=41: 0.762 |

The best fixed k differs by dataset (small for the cell lines, large for the pooled donors) and the leave-one-out log-loss and AIC
(identical choices here) follow it; BIC, whose penalty grows with ln N, over-smooths. Log-loss is the default `--k-criterion`; the grid was
then widened down to 0.18 x k0 because log-loss still improved at the small edge on the cell lines (it picks 11-14, AP within 0.003 of the best
fixed k) and has an interior optimum on haec (k=14 of 7-160, with the final feature set).

### `--sim-ratio`

AP by ratio (0.5 / 1 / 2 / 4), with auto neighbours and PCs: haec 0.397 / 0.398 / 0.401 / 0.404, high 0.793 / 0.801 / 0.804 / 0.804,
low 0.757 / 0.771 / 0.774 / 0.776. The gain flattens at 2 to 4, and from 1 to 2 it is +0.003 to +0.004. `--sim-ratio auto` (split-half
Spearman-Brown to reliability 0.95, clamped to 1-4) picked 2.5 (haec, split-half 0.80), 1 (high, 0.93) and 1 (low, 0.91): less simulation
where the scores are already stable, more where they are not. On unlabelled stores: brain10k ATAC 1 (0.92) and RNA 1 (0.96), SHARE lung 1, skin 1, GM3T3 2, K562 4,
SHARE brain 4 (0.52), 3T3 hg19 and mm10 4 (0.16 and 0.20: sparse, noisy scores, capped at 4).

### `--n-features`: detected in a fraction of the cells

AP by number of tiles (haec / high / low): 5k 0.344 / 0.646 / 0.581, 10k 0.365 / 0.727 / 0.661, 25k 0.373 / 0.778 / 0.739, 50k 0.401 / 0.804 / 0.774,
100k 0.408 / 0.814 / 0.791, 200k 0.415 / 0.820 / 0.801, 400k 0.425 / 0.817 / 0.803, 800k 0.420 / 0.817 / 0.801, 1.6M 0.418 / 0.817 / 0.800.
It keeps rising to 200-400k features and then flattens, so the default 50000 is too low for 500 bp tiles (6.4M of them): 0.02-0.03 AP lost.
The right number scales with the feature space (brain10k is a peak matrix of 130k features, where 50000 is 38%) and with the cell
number, so `--n-features auto[:F]` counts the features detected in at least a fraction F of the scored cells (and in at least two cells):

| F | haec | high | low |
|---|---|---|---|
| 0.01 | 222k: 0.414 | 94k: 0.815 | 79k: 0.784 |
| 0.005 (auto) | 508k: 0.416 | 207k: 0.820 | 173k: 0.801 |
| 0.002 | | | 500k: 0.805 |

F = 0.005 sits on the plateau everywhere (within 0.009 AP of the best count) and is the default of `auto`; clamped to 10k-1M. Chosen on unlabelled
stores: brain10k peaks 130014 (all), SHARE lung 94k, brain 105k, skin 170k, 3T3 hg19 104k, 3T3 mm10 72k, GM3T3 110k, K562 75k. Cost: the LSI grows
with the feature count (508k features: +60 s on haec).

### All four together

| store | default AP / AUC | all auto AP / AUC | seconds default -> auto |
|---|---|---|---|
| haec | 0.387 / 0.543 | 0.418 / 0.533 | 30 -> 131 |
| high | 0.703 / 0.787 | 0.816 / 0.871 | 52 -> 99 |
| low | 0.686 / 0.839 | 0.795 / 0.891 | 37 -> 71 |

`--n-pcs auto-asymptote --n-neighbors auto --sim-ratio auto --n-features auto`. On the haec RNA store (`scDoublet-rna`, same donors) every
setting is within noise (AP 0.498-0.508 for 10-30 PCs, ratios 1-4, auto k): pooled donors share their cell types, so expression cannot
tell their doublets apart, and the autos are neutral there.

(Superseded by section 5: the autos became the defaults.) Defaults were unchanged: the autos were opt-in. The evidence above says the defaults (30 PCs, 50000 features) are worse on these data; switching
them is a decision about reproducing earlier runs (brain10k matrix ATAC at `--threshold 0.2` flags 349 with the old defaults).

## 5. Autos are now the defaults; species-mix check

Decision (`--n-pcs` later became `auto-ensemble` for both tools, 5c and 5f): `--n-pcs auto-asymptote`, `--sim-ratio auto`, `--n-features auto` (ATAC) and `--n-neighbors auto` are the defaults of `scDoublet-atac-rs`
and `scDoublet-rna-rs`. The old values (`--n-pcs 30 --n-features 50000 --sim-ratio 2`, `--n-neighbors` = round(0.5 sqrt(n))) still work as explicit
arguments. `scDoublet-amulet --min-fragments` stays 500 (auto moves 0-5 calls per dataset, no labelled gain). Unit tests that plant doublets in a
two-population toy store pin `--n-pcs 10` and `--n-neighbors`: on that store the scree is one dominant component and noise, `auto-asymptote` keeps
3 PCs and recall falls from 0.97 (10 PCs) to 0.82; this is the underfit noted in section 4, accepted because the labelled stores prefer it.

Species mixes as ground truth (SHARE GM3T3 and K562; the stores hold hg19 and mm10 tiles, so each cell has a human and a mouse fragment share;
`minor` = min share; labels used only to score). Among the scored cells (>= 1000 fragments) only 3 (GM3T3) and 6 (K562) have minor >= 0.2: the
data are almost free of cross-species doublets, so AP is not defined usefully. What the calls look like (SHARE tools, defaults old -> new):

| store | old defaults | new defaults |
|---|---|---|
| GM3T3 (2278 scored) | no valley, expected-rate fallback: 133 flagged, 3 with minor >= 0.1 (median minor 0.008) | valley found: 6 flagged, all 3 cross-species cells among them |
| K562 (2062 scored) | valley: 2 flagged, both cross-species | valley: 3 flagged, all cross-species |

The old GM3T3 run flagged 130 single-species cells; the new one flags none of that kind except 3 low-minor calls.

Not folded in: DOGMA (no genotype labels and fragments need a tabix index) and BMMC (no fragments, no labels): neither can give doublet truth.

### 5a. Follow-ups: dominant first component, runtime

- `asymptote` measures the plateau height from the second component when the first is more than twice as tall (two populations or species).
  Toy two-population store: recall of planted doublets at the auto choice 0.82 -> 0.87 (10 PCs: 0.93). The labelled stores are unaffected
  (their first component is not dominant): PCs 5 / 10 / 9 and AP 0.418 / 0.816 / 0.795 as before.
- Runtime of the new defaults on haec (6355 cells, 508k features, 32 threads): 131 s -> 66 s with `--max-pcs` 20 instead of 50 (high 80 -> 59 s,
  low 57 -> 40 s; same PCs, same AP within 0.0004). Where the rest goes: 26 s for the old defaults, +19 s for 508k instead of 50k features,
  +5 s for the 20-component fit, +1-6 s each for auto k and auto ratio. The feature count is the price of the AP gain (section 4: 50k loses
  0.02-0.03); `--n-features auto:0.01` halves it at -0.017 AP on `low`.
- Benchmark coverage is three genotype-labelled stores plus two species mixes with almost no doublets (3 and 6 cross-species cells). No other
  dataset in `data/README.md` has doublet truth: DOGMA has no genotype labels, BMMC no fragments and no labels.

### 5b. Two more genotype-labelled stores (HAEC lanes 6 and 7) and an honest tally

Fetched from GSE228428 (see `data/README.md`): lane 6 (4,632 scored cells, 36.4% demuxlet doublets) and lane 7 (4,544 scored, 36.5%), ATAC tiles at 500 bp.
Old defaults (`--n-pcs 30 --n-features 50000 --sim-ratio 2 --n-neighbors 35`) against the new defaults, AP / AUC:

| store | old | new | PCs chosen | features | seconds old -> new (some runs shared the machine) |
|---|---|---|---|---|---|
| haec lane 3 | 0.387 / 0.543 | 0.418 / 0.533 | 5 | 508k | 30 -> 66 |
| archr high | 0.703 / 0.787 | 0.816 / 0.871 | 10 | 207k | 52 -> 59 |
| archr low | 0.686 / 0.839 | 0.795 / 0.891 | 9 | 173k | 37 -> 40 |
| haec lane 6 | 0.421 / 0.526 | 0.465 / 0.528 | 6 | 763k | 30 -> 93 |
| haec lane 7 | 0.510 / 0.596 | 0.458 / 0.527 | 5 | 887k | 33 -> 94 |

The new defaults win on four of five stores (mean AP +0.049 over the five; +0.11 on the two cell-line mixes, +0.03 to +0.05 on lanes 3 and 6) and
lose 0.05 AP on lane 7. One factor at a time on lane 7 (AP; old = 0.510): `--n-neighbors auto` 0.514, `--sim-ratio auto` 0.513, `--n-features auto` 0.506,
`--n-pcs auto-asymptote` 0.466: only the PC count costs. Fixed PC counts on the two lanes (AP):

| PCs | 5 | 10 | 15 | 20 | 30 |
|---|---|---|---|---|---|
| lane 6 | 0.471 | 0.469 | 0.452 | 0.437 | 0.419 |
| lane 7 | 0.457 | 0.486 | 0.501 | 0.509 | 0.506 |

The best count is 5 on lane 6 and 20-30 on lane 7, so no single fixed number works either (the old 30 is the worst on lane 6, the new 5-6 is the worst on
lane 7), and the scree cannot tell them apart: lane 7's curve has its elbow at 5-6 whatever TAU (0.1, 0.05 and 0.02 all pick 6 PCs and AP 0.466-0.471);
the extra signal sits in weak later components of the pooled-donor data. On these pooled-donor lanes the signal is faint (AUC 0.53-0.60, AP against a
0.365 prevalence), so differences of a few hundredths of AP may be partly noise (no bootstrap was run). This is the known limit of the scree rule; `--n-pcs 30` restores the old behaviour
on lane 7-like data.

### 5c. `--n-pcs auto-ensemble` (ATAC default)

A label-free criterion for the PC count was tried first and does not work: the best leave-one-out log-loss of observed vs simulated cells falls with
fewer PCs on both HAEC lanes (lane 6: 6965 at 5 PCs, 7800 at 10, 8548 at 30; lane 7: 6777 at 5, 8210 at 30), because simulated doublets are always easiest
to separate in a small space, while lane 7's AP prefers 20-30. Instead the ATAC tool scores the asymptote choice k, 2k and 4k (capped at `--max-pcs` 20)
and averages the Bayesian scores, so it can no longer land on the worst count. AP, five labelled stores (all other settings at the new defaults):

| store | old defaults | auto-asymptote | auto-ensemble | PC counts averaged |
|---|---|---|---|---|
| haec lane 3 | 0.387 | 0.418 | 0.434 | 5, 10, 20 |
| archr high | 0.703 | 0.816 | 0.817 | 10, 20 |
| archr low | 0.686 | 0.795 | 0.800 | 9, 18, 20 |
| haec lane 6 | 0.421 | 0.465 | 0.469 | 6, 12, 20 |
| haec lane 7 | 0.510 | 0.458 | 0.489 | 5, 10, 20 |
| mean | 0.541 | 0.590 | 0.602 | |

The ensemble is at least as good as the single scree choice on every store and recovers 0.03 of the 0.05 lost on lane 7 (it is still 0.02 below the old
30 PCs there). Cost: two extra kNN passes, haec 66 s -> 71 s. `scDoublet-rna` kept `auto-asymptote` at this point (changed in 5f; no labelled store separated RNA settings; the HAEC RNA
store is flat).

### 5d. Held-out check: HAEC lanes 4 and 5

The ensemble was chosen after seeing the five stores above. Lanes 4 (4,888 scored cells, 25.1% doublets) and 5 (5,030, 27.6%) were fetched afterwards and touched
by nothing before this table. AP (AUC): old defaults (`--n-pcs 30 --n-features 50000 --sim-ratio 2 --n-neighbors 35`), `auto-asymptote`, `auto-ensemble` (default):

| store | old | auto-asymptote | auto-ensemble |
|---|---|---|---|
| haec lane 4 | 0.336 (0.546) | 0.310 (0.470) | 0.332 (0.488) |
| haec lane 5 | 0.400 (0.619) | 0.442 (0.610) | 0.472 (0.634) |

The ensemble again beats the plain scree choice on both held-out lanes (+0.022, +0.030 AP), ties the old defaults on lane 4 and beats them by 0.07 on lane 5.
Lane 4 is close to chance for every setting (AUC 0.47-0.55 against a 0.251 prevalence): pooled-donor doublets of cells of one cell type leave little signal.
Mean AP over the seven labelled stores: old 0.492, auto-asymptote 0.529, auto-ensemble 0.545. Not fetched: lanes 1 and 2 (2 GB of fragments each; the
`snt` and `sil1b` conditions); the evidence above is consistent across seven stores, so they were left out.

### 5e. HAEC lanes 1 and 2, the toy store, and the nine-store tally

Lanes 1 (`snt`, 3,244 scored cells, 67.0% doublets) and 2 (`sil1b`, 5,634, 60.8%) are the remaining HAEC lanes; both are very doublet-rich, so AP is high for any
score. AP (AUC): old defaults (`--n-neighbors` 28 and 38), `auto-asymptote`, `auto-ensemble`:

| store | old | auto-asymptote | auto-ensemble |
|---|---|---|---|
| haec lane 1 | 0.760 (0.606) | 0.751 (0.554) | 0.761 (0.565) |
| haec lane 2 | 0.701 (0.583) | 0.712 (0.566) | 0.712 (0.567) |

Mean AP over the nine labelled stores (archr high, low; HAEC lanes 1-7): old 0.545, auto-asymptote 0.574, auto-ensemble 0.587. The ensemble has the best or
tied-best AP on seven of nine; the old defaults are ahead by 0.004 on lane 4 and 0.021 on lane 7. Caveat on AUC: on four faint-signal HAEC lanes (1, 2, 4, 7)
the old defaults' AUC is higher (lane 1 0.606 vs 0.565, lane 2 0.583 vs 0.567, lane 4 0.546 vs 0.488, lane 7 0.596 vs 0.548) although their AP is lower or about equal: the new
defaults rank the top of the list better (what the expected-rate cut uses) but not the bulk. On the two cell-line mixes both metrics favour the new defaults by a wide margin.

Toy store (ATAC, two populations plus planted doublets): recall at a 7% cut is 0.78 at 3 PCs, 0.95 at 10 PCs, 0.98 with `auto-asymptote` (after the dominant-first-component
fix) and 1.00 with `auto-ensemble`, so the underfit of section 5a is gone for ATAC. `scDoublet-rna` kept `auto-asymptote` here (changed in 5f) (RNA toy: 0.87 vs 0.93 at 10 PCs, 4 of 60 planted doublets).

Not available: doublet labels for DOGMA (no genotype labels) and BMMC (no fragments, no labels).

### 5f. RNA tool on seven labelled RNA stores; `auto-ensemble` is the default there too

The HAEC RNA matrices of all seven lanes (`filtered_feature_bc_matrix.h5` through `scRNA-rs` defaults, same demuxlet labels, QC-passing cells only) give seven labelled RNA
stores. AP (AUC); old = `--n-pcs 30 --sim-ratio 2 --n-neighbors` k0 (28-40), asymptote and ensemble use the new defaults otherwise. PCs chosen by the scree rule: 13-16 of 50.

| store | scored | old | auto-asymptote | auto-ensemble |
|---|---|---|---|---|
| lane 3 | 6428 | 0.508 (0.553) | 0.504 (0.558) | 0.509 (0.552) |
| lane 1 | 3246 | 0.823 (0.650) | 0.814 (0.644) | 0.820 (0.647) |
| lane 2 | 5682 | 0.780 (0.647) | 0.772 (0.637) | 0.776 (0.640) |
| lane 4 | 4706 | 0.376 (0.481) | 0.372 (0.493) | 0.382 (0.487) |
| lane 5 | 3918 | 0.489 (0.634) | 0.452 (0.603) | 0.476 (0.608) |
| lane 6 | 3497 | 0.443 (0.490) | 0.478 (0.543) | 0.472 (0.521) |
| lane 7 | 4134 | 0.520 (0.563) | 0.541 (0.596) | 0.530 (0.576) |
| mean AP | | 0.5627 | 0.5617 | 0.5665 |

The plain scree choice was not better than 30 PCs on RNA (mean AP -0.001, worse on 5 of 7 stores, -0.037 on lane 5); the earlier `scDoublet-rna` default of
`auto-asymptote` therefore had no support in the labels. The ensemble has the highest mean (+0.004 over the old default, +0.005 over the scree choice): ahead of the
scree choice on 5 of 7 stores (behind on lanes 6 and 7) and of the old default on 4 of 7 (+0.029 on lane 6; -0.013 on lane 5). The effect on RNA is small, an order of magnitude below ATAC's; it is the
default so that both tools share one rule and because it was never the worst of the three on average. Toy RNA store: recall of planted doublets at 15 neighbours is at least
0.6 for the ensemble (test).

### 5g. Tried and rejected: a wider ensemble cap against the AUC gap

`--max-pcs 40` (the ensemble can reach 4k up to 40 PCs instead of 20) on the faint-signal lanes and `low`, AUC / AP against the default cap of 20:
lane 1 0.565 / 0.760 (0.565 / 0.761), lane 2 0.575 / 0.717 (0.567 / 0.712), lane 4 0.497 / 0.336 (0.488 / 0.332), lane 7 0.556 / 0.497 (0.548 / 0.489), low 0.888 / 0.800 (0.890 / 0.800).
Gains are about +0.008 AUC and +0.005 AP on three lanes and nothing on the others; the AUC gap to the old defaults remains (lane 4: 0.497 against 0.546)
and the LSI fit costs 20-35% more time, so the default cap stays at 20. The gap is the price of the scree-sized spaces that win on AP and on the cell-line mixes.
