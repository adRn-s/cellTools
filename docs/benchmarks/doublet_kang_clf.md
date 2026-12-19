# `cellDoublet-rna --score classifier` on Kang 2018 PBMC

Test of the finding in `doublet_kang_ablation.md` (the classifier carries scDblFinder's AP gain) in our own tool. `--score classifier` is new and
opt-in; `--score knn` (the Bayes-adjusted simulated-neighbour fraction) stays the default.

Data and labels as in `doublet_kang_pbmc.md` (Kang 2018, demuxlet doublet labels, ambs dropped; demuxlet misses same-donor doublets, about 1 in 8 with 8
donors, so recall is a lower bound). Script `doublet_kang_clf.py`, TSV `doublet_kang_clf.tsv`: 5 lanes, seeds 0, 1, 2, `--threshold auto`, `-p 4`,
everything else at defaults. The scDblFinder rows are the means of `doublet_kang_external.tsv` (same cells, seeds 0, 1, 2), not rerun.

## What `--score classifier` does

The simulated doublets, PCs and neighbour-count choice are unchanged. After the neighbour-fraction step the observed cells and the simulated
doublets are the two classes of a gradient-boosted classifier (`rust/src/gbm.rs`: logistic loss, depth-3 trees on 32 quantile bins, 100 trees,
learning rate 0.1, at least 20 rows per leaf). Features per row: the simulated fraction among the nearest 5, 10, 20 and 40 neighbours (self excluded),
the log library size (sum of the two parents for a simulated row), and the first 5 PCs. Scores are 3-fold out-of-fold probabilities, so no
row is scored by a model that saw it, and the existing threshold code runs on them unchanged. One round: no retraining after removing called doublets
(scDblFinder `iter = 3`). No new dependency.

## AUC (mean of 3 seeds)

| score | A | B | C | ctrl | stim |
|---|---|---|---|---|---|
| ours, `--score knn` (current) | 0.818 | 0.750 | 0.814 | 0.897 | 0.880 |
| ours, `--score classifier` | 0.834 | 0.773 | 0.828 | 0.904 | 0.910 |
| scDblFinder default | 0.820 | 0.812 | 0.846 | 0.931 | 0.932 |

## AP (mean of 3 seeds)

AP of a random ranking equals the DBL fraction (A 3.7%, B 3.3%, C 6.0%, ctrl and stim 11.5%).

| score | A | B | C | ctrl | stim |
|---|---|---|---|---|---|
| ours, `--score knn` (current) | 0.376 | 0.210 | 0.413 | 0.621 | 0.597 |
| ours, `--score classifier` | 0.513 | 0.319 | 0.545 | 0.617 | 0.617 |
| scDblFinder default | 0.537 | 0.444 | 0.577 | 0.701 | 0.704 |

## F1 at `--threshold auto` (mean of 3 seeds)

| score | A | B | C | ctrl | stim |
|---|---|---|---|---|---|
| ours, `--score knn` (current) | 0.400 | 0.268 | 0.483 | 0.508 | 0.509 |
| ours, `--score classifier` | 0.490 | 0.295 | 0.577 | 0.502 | 0.523 |
| scDblFinder default | 0.495 | 0.428 | 0.545 | 0.737 | 0.737 |

Cells called at the threshold:

| score | A | B | C | ctrl | stim |
|---|---|---|---|---|---|
| ours, `--score knn` (current) | 202 | 234 | 336 | 836 | 812 |
| ours, `--score classifier` | 201 | 443 | 339 | 840 | 1553 |
| scDblFinder default | 207 | 266 | 468 | 1913 | 1892 |

## Helper output (`tuning_gain_check.py`, baseline `knn`)

### AUC

```
auc: knn -> classifier
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.8180    0.8341   +0.0161   0.0037  gain
kang_B                3    0.7504    0.7731   +0.0227   0.0068  gain
kang_C                3    0.8139    0.8285   +0.0146   0.0019  gain
kang_ctrl             3    0.8965    0.9038   +0.0072   0.0008  gain
kang_stim             3    0.8800    0.9095   +0.0295   0.0018  gain
PASS
```

### AP

```
ap: knn -> classifier
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.3761    0.5134   +0.1373   0.0097  gain
kang_B                3    0.2100    0.3187   +0.1087   0.0125  gain
kang_C                3    0.4133    0.5452   +0.1319   0.0114  gain
kang_ctrl             3    0.6210    0.6169   -0.0041   0.0065  noise
kang_stim             3    0.5973    0.6174   +0.0202   0.0048  gain
PASS
```

### F1

```
f1: knn -> classifier
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4000    0.4896   +0.0896   0.0063  gain
kang_B                3    0.2675    0.2952   +0.0277   0.0884  noise
kang_C                3    0.4828    0.5769   +0.0941   0.0061  gain
kang_ctrl             3    0.5079    0.5023   -0.0056   0.0088  noise
kang_stim             3    0.5087    0.5234   +0.0147   0.0538  noise
PASS
```

## Finding

- Helper verdict is PASS on AUC (5 of 5 lanes gain, +0.007 to +0.030), AP (4 gain, 1 noise) and F1 (2 gain, 3 noise).
- AP rises by 0.11 to 0.14 on lanes A, B, C and by 0.02 on stim; ctrl is unchanged (-0.004, noise). That closes about 85% (A), 47% (B), 80% (C) and 19%
  (stim) of the AP gap to scDblFinder; ctrl, where scDblFinder is at 0.70 against our 0.62, stays open.
- The F1 gain is on lanes A and C. The number of called cells jumps on B (234 to 443) and stim (812 to 1553) because the valley rule runs on a
  probability scale it was not built for; precision falls on stim (0.74 to 0.63) while recall rises (0.39 to 0.54). The ranking gain is the result; the
  threshold on classifier scores is not validated.
- The default stays `knn`: this branch adds the option, and the evidence is one dataset family (see below).

## Not verified

- Only Kang (PBMC, 8 donors, demuxlet labels). The HAEC lanes, whose labels give AUC near 0.5 for every method, and ArchR/SHARE-seq were not run, so a
  default change is not justified on this evidence alone even though the helper prints PASS.
- Features, tree depth, number of trees and the number of folds were set once and not tuned; no ablation of which features matter, no `iter > 1`.
- The threshold rule on probabilities (`auto`, valley and the expected-rate fallback) was not checked per lane; called counts differ strongly from
  `knn` on B and stim.
- Run time and memory were not measured; the classifier adds one extra exact kNN (k = 40) and 3 model fits on the observed plus simulated rows.
- Out-of-fold scoring of simulated rows is meant for the threshold; whether it is better than a single in-sample fit for the observed scores was not tested.
