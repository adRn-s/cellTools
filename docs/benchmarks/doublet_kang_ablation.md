# scDblFinder component ablation on Kang 2018 PBMC

Which part of scDblFinder explains its ranking gain over `scDoublet-rna` in `doublet_kang_pbmc.md`? Each variant changes one argument of
`scDblFinder` 1.26.9 (R 4.4, xgboost 2.1.4) from its defaults, on the same QC-kept cells, seeds 0, 1, 2, 5 Kang lanes. Scripts:
`doublet_kang_ablation.R` (variants), `doublet_kang_ablation.py` (`prep` and `score`), TSV `doublet_kang_ablation.tsv`. The scDblFinder
rows of `doublet_kang_pbmc.md` are the `default` setting here (same numbers, same seeds). Helper: `tuning_gain_check.py`, baseline `default`:
a FAIL means the variant is not better than the scDblFinder default; it is not a verdict on a default of ours.

## Correction to `doublet_kang_pbmc.md`

That file said scDblFinder simulates doublets between clusters only. That is not the default. With `clusters = NULL` (the default)
scDblFinder makes purely random artificial doublets, as `scDoublet-rna` does (`?scDblFinder`: "If `clusters` is NULL or FALSE, purely random
artificial doublets will be generated"; `propRandom` is ignored then). A first run with `propRandom = 1` gave results identical to the default and
to `score = "weighted"` in every metric; those two settings were dropped. The cross-cluster variant is `clusters = TRUE`.

## Variants

| setting | argument | what changes |
|---|---|---|
| `default` | none | random artificial doublets, xgboost classifier on neighbour and library-size features, `iter = 3`, rate from the cell count |
| `iter1` | `iter = 1` | one round, no retraining on called doublets |
| `weighted` | `score = "weighted"` | no classifier: weighted sum of the neighbour ratio and the cxds score |
| `dbr6` | `dbr = 0.06` | expected rate fixed at 6%, as in `scDoublet-rna` (affects the calls only) |
| `cluster_xgb` | `clusters = TRUE` | artificial doublets only between fast clusters (9 to 13 clusters), classifier kept |

`score = "ratio"` failed inside scDblFinder (the thresholding step stops with a missing value, also with `method` set) and is not reported.

## AUC (mean of 3 seeds)

| variant | A | B | C | ctrl | stim |
|---|---|---|---|---|---|
| ours (`scDoublet-rna`, auto) | 0.818 | 0.750 | 0.814 | 0.897 | 0.880 |
| scDblFinder default | 0.820 | 0.812 | 0.846 | 0.931 | 0.932 |
| `iter = 1` | 0.812 | 0.807 | 0.843 | 0.930 | 0.932 |
| `score = "weighted"` | 0.778 | 0.811 | 0.824 | 0.923 | 0.922 |
| `dbr = 0.06` | 0.820 | 0.808 | 0.845 | 0.930 | 0.932 |
| `clusters = TRUE` | 0.822 | 0.812 | 0.846 | 0.924 | 0.924 |

## AP (mean of 3 seeds)

AP of a random ranking equals the DBL fraction (A 3.7%, B 3.3%, C 6.0%, ctrl and stim 11.5%).

| variant | A | B | C | ctrl | stim |
|---|---|---|---|---|---|
| ours (`scDoublet-rna`, auto) | 0.376 | 0.210 | 0.413 | 0.621 | 0.597 |
| scDblFinder default | 0.537 | 0.444 | 0.577 | 0.701 | 0.704 |
| `iter = 1` | 0.522 | 0.433 | 0.549 | 0.689 | 0.679 |
| `score = "weighted"` | 0.433 | 0.396 | 0.508 | 0.685 | 0.674 |
| `dbr = 0.06` | 0.554 | 0.444 | 0.570 | 0.699 | 0.699 |
| `clusters = TRUE` | 0.494 | 0.403 | 0.568 | 0.678 | 0.667 |

## F1 (mean of 3 seeds; ours at `auto` threshold)

| variant | A | B | C | ctrl | stim |
|---|---|---|---|---|---|
| ours (`scDoublet-rna`, auto) | 0.400 | 0.268 | 0.483 | 0.508 | 0.509 |
| scDblFinder default | 0.495 | 0.428 | 0.545 | 0.737 | 0.737 |
| `iter = 1` | 0.489 | 0.427 | 0.539 | 0.728 | 0.724 |
| `score = "weighted"` | 0.431 | 0.378 | 0.469 | 0.668 | 0.671 |
| `dbr = 0.06` | 0.459 | 0.396 | 0.528 | 0.717 | 0.723 |
| `clusters = TRUE` | 0.519 | 0.451 | 0.598 | 0.726 | 0.728 |

## Helper output

### AUC

```
auc: default -> iter1
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.8205    0.8115   -0.0090   0.0074  loss
kang_B                3    0.8122    0.8072   -0.0050   0.0076  noise
kang_C                3    0.8461    0.8430   -0.0030   0.0060  noise
kang_ctrl             3    0.9313    0.9299   -0.0013   0.0018  noise
kang_stim             3    0.9325    0.9323   -0.0002   0.0022  noise
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
auc: default -> weighted
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.8205    0.7782   -0.0423   0.0074  loss
kang_B                3    0.8122    0.8114   -0.0008   0.0041  noise
kang_C                3    0.8461    0.8240   -0.0220   0.0077  loss
kang_ctrl             3    0.9313    0.9232   -0.0080   0.0018  loss
kang_stim             3    0.9325    0.9222   -0.0103   0.0022  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
auc: default -> dbr6
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.8205    0.8200   -0.0005   0.0074  noise
kang_B                3    0.8122    0.8078   -0.0044   0.0068  noise
kang_C                3    0.8461    0.8454   -0.0007   0.0030  noise
kang_ctrl             3    0.9313    0.9297   -0.0016   0.0018  noise
kang_stim             3    0.9325    0.9320   -0.0005   0.0022  noise
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
auc: default -> cluster_xgb
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.8205    0.8221   +0.0016   0.0074  noise
kang_B                3    0.8122    0.8116   -0.0007   0.0055  noise
kang_C                3    0.8461    0.8456   -0.0004   0.0030  noise
kang_ctrl             3    0.9313    0.9235   -0.0077   0.0028  loss
kang_stim             3    0.9325    0.9245   -0.0080   0.0035  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

### AP

```
ap: default -> iter1
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.5373    0.5224   -0.0149   0.0226  noise
kang_B                3    0.4439    0.4327   -0.0111   0.0211  noise
kang_C                3    0.5766    0.5488   -0.0278   0.0200  loss
kang_ctrl             3    0.7011    0.6891   -0.0120   0.0070  loss
kang_stim             3    0.7042    0.6793   -0.0248   0.0021  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
ap: default -> weighted
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.5373    0.4328   -0.1046   0.0215  loss
kang_B                3    0.4439    0.3961   -0.0478   0.0334  loss
kang_C                3    0.5766    0.5075   -0.0691   0.0095  loss
kang_ctrl             3    0.7011    0.6852   -0.0159   0.0047  loss
kang_stim             3    0.7042    0.6736   -0.0305   0.0046  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
ap: default -> dbr6
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.5373    0.5545   +0.0171   0.0215  noise
kang_B                3    0.4439    0.4436   -0.0003   0.0211  noise
kang_C                3    0.5766    0.5698   -0.0069   0.0150  noise
kang_ctrl             3    0.7011    0.6987   -0.0024   0.0047  noise
kang_stim             3    0.7042    0.6991   -0.0050   0.0038  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
ap: default -> cluster_xgb
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.5373    0.4939   -0.0435   0.0215  loss
kang_B                3    0.4439    0.4032   -0.0406   0.0361  loss
kang_C                3    0.5766    0.5675   -0.0091   0.0095  noise
kang_ctrl             3    0.7011    0.6775   -0.0235   0.0057  loss
kang_stim             3    0.7042    0.6674   -0.0368   0.0095  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

### F1

```
f1: default -> iter1
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4954    0.4890   -0.0065   0.0186  noise
kang_B                3    0.4282    0.4274   -0.0008   0.0145  noise
kang_C                3    0.5448    0.5388   -0.0060   0.0132  noise
kang_ctrl             3    0.7369    0.7278   -0.0090   0.0029  loss
kang_stim             3    0.7368    0.7241   -0.0127   0.0021  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
f1: default -> weighted
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4954    0.4309   -0.0645   0.0082  loss
kang_B                3    0.4282    0.3783   -0.0499   0.0059  loss
kang_C                3    0.5448    0.4692   -0.0756   0.0071  loss
kang_ctrl             3    0.7369    0.6679   -0.0689   0.0096  loss
kang_stim             3    0.7368    0.6708   -0.0660   0.0021  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
f1: default -> dbr6
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4954    0.4594   -0.0360   0.0250  loss
kang_B                3    0.4282    0.3962   -0.0320   0.0168  loss
kang_C                3    0.5448    0.5275   -0.0173   0.0114  loss
kang_ctrl             3    0.7369    0.7170   -0.0199   0.0029  loss
kang_stim             3    0.7368    0.7227   -0.0141   0.0036  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
f1: default -> cluster_xgb
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4954    0.5192   +0.0238   0.0066  gain
kang_B                3    0.4282    0.4509   +0.0226   0.0043  gain
kang_C                3    0.5448    0.5984   +0.0536   0.0209  gain
kang_ctrl             3    0.7369    0.7258   -0.0110   0.0029  loss
kang_stim             3    0.7368    0.7275   -0.0092   0.0021  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

## Finding

- **The classifier carries the AP.** Dropping it (`weighted`) costs AP on all 5 lanes (-0.016 to -0.105) and AUC on A and C (-0.042, -0.022).
  `iter1` changes AUC by at most -0.009 and AP by -0.01 to -0.03 on all lanes. `dbr6` changes AUC by at most -0.004 and AP by -0.007 to +0.017.
- **scDblFinder without its classifier still ranks above ours on AP** (A 0.433 against 0.376, B 0.396 against 0.210, C 0.508 against 0.413, ctrl 0.685
  against 0.621, stim 0.674 against 0.597) while its AUC is 0.01 to 0.05 above ours on B, C, ctrl and stim and 0.04 below on A. Features or scoring
  other than the classifier explain the rest of the AP gap; that part is not isolated here.
- **Cross-cluster simulation does not rank better** (`cluster_xgb`: AUC -0.007 and -0.008 on ctrl and stim, AP -0.04 on A and B, -0.02 and -0.04 on ctrl and stim). It calls fewer
  cells and raises precision, which lifts F1 on A, B, C (+0.02 to +0.05) and lowers it on ctrl and stim (-0.01). This agrees with
  `doublet_kang_xclust.md`, where the same change in our own tool gave no ranking gain.
- Nothing here argues for changing `cellDoublet-rna-rs` defaults. A classifier on neighbour features is the direction a change would take.

## Not verified

- Labels are demuxlet: same-donor doublets (about 1 in 8) count as singlets, ambs are dropped; AUC and AP are against these labels only.
- One dataset family (PBMC, 8 donors). The ranking of the variants may differ on tissue with continuous states.
- The variants change one argument each; no interactions (for example `clusters = TRUE` with `iter = 1`) and no tuning of the xgboost
  parameters or of `nfeatures`, `dims` or `includePCs`.
- No classifier was added to `cellDoublet-rna-rs`, so that it would close the gap is a hypothesis; `weighted` shows the classifier carries AP in scDblFinder, not that
  it would in our code.
- `score = "ratio"` failed; the cxds part of `weighted` was not separated from the neighbour ratio.
- The `cluster_xgb` variant used scDblFinder's fast clustering, not the Leiden clustering of `doublet_kang_xclust.md`.
