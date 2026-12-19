# `--score classifier --threshold auto`: valley rule against expected rate

Item 1 of card #79. `--threshold auto` takes the histogram valley of the simulated scores and falls back to the expected-rate cut (top
`--expected-doublet-rate`, 6% by default) when there is no valley. The valley rule was built for the kNN scores. On classifier probabilities it is
seed dependent: on some seeds the histogram has a low valley (cut-off 0.28 to 0.39) and calls far too many cells, on others it has none and the
fallback calls 6%. Change: with `--score classifier`, `--threshold auto` uses the expected-rate cut directly and prints a NOTE. `--threshold valley`,
`estimate`, `expected` and a number behave as before; `--score knn` is untouched. Script `doublet_threshold_clf.py`, TSV `doublet_threshold_clf.tsv`
(Kang 2018 PBMC lanes A, B, C, ctrl, stim, SHARE-seq brain; seeds 0, 1, 2; `-p 4`). The classifier scores are identical in both settings; only the cut changes.

## Called cells per seed (0/1/2)

| sample | knn | classifier, valley rule (old) | classifier, expected rate (new) |
|---|---|---|---|
| kang_A | 200/204/201 | 202/201/201 | 202/201/201 |
| kang_B | 235/233/235 | 468/235/627 | 234/235/235 |
| kang_C | 334/336/337 | 339/338/339 | 339/338/339 |
| kang_ctrl | 833/838/838 | 839/839/841 | 839/839/841 |
| kang_stim | 816/814/806 | 808/809/3041 | 808/809/805 |
| shareseq_brain | 240/238/239 | 240/240/1681 | 240/240/240 |

The valley rule calls 468, 235, 627 on Kang B (4012 cells), 808, 809, 3041 on stim (14345 cells) and 240, 240, 1681 on brain. The expected-rate rule calls
the same count on every seed. On A, C and ctrl the valley rule already fell back on all seeds, so the output is identical.

## Metrics (mean of 3 seeds, Kang labels)

| sample | metric | knn | valley | expected |
|---|---|---|---|---|
| kang_A | precision | 0.319 | 0.391 | 0.391 |
| kang_A | recall | 0.536 | 0.656 | 0.656 |
| kang_A | f1 | 0.400 | 0.490 | 0.490 |
| kang_A | ap | 0.376 | 0.513 | 0.513 |
| kang_A | auc | 0.818 | 0.834 | 0.834 |
| kang_B | precision | 0.203 | 0.201 | 0.293 |
| kang_B | recall | 0.391 | 0.637 | 0.563 |
| kang_B | f1 | 0.268 | 0.295 | 0.385 |
| kang_B | ap | 0.210 | 0.319 | 0.319 |
| kang_B | auc | 0.750 | 0.773 | 0.773 |
| kang_C | precision | 0.461 | 0.548 | 0.548 |
| kang_C | recall | 0.507 | 0.609 | 0.609 |
| kang_C | f1 | 0.483 | 0.577 | 0.577 |
| kang_C | ap | 0.413 | 0.545 | 0.545 |
| kang_C | auc | 0.814 | 0.828 | 0.828 |
| kang_ctrl | precision | 0.737 | 0.727 | 0.727 |
| kang_ctrl | recall | 0.387 | 0.384 | 0.384 |
| kang_ctrl | f1 | 0.508 | 0.502 | 0.502 |
| kang_ctrl | ap | 0.621 | 0.617 | 0.617 |
| kang_ctrl | auc | 0.897 | 0.904 | 0.904 |
| kang_stim | precision | 0.744 | 0.629 | 0.723 |
| kang_stim | recall | 0.386 | 0.536 | 0.373 |
| kang_stim | f1 | 0.509 | 0.523 | 0.493 |
| kang_stim | ap | 0.597 | 0.617 | 0.617 |
| kang_stim | auc | 0.880 | 0.910 | 0.910 |

## Helper output (`tuning_gain_check.py`, baseline `classifier_valley`)

```
== f1
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4896    0.4896   +0.0000   0.0063  noise
kang_B                3    0.2952    0.3850   +0.0898   0.0884  noise
kang_C                3    0.5769    0.5769   +0.0000   0.0061  noise
kang_ctrl             3    0.5023    0.5023   +0.0000   0.0088  noise
kang_stim             3    0.5234    0.4926   -0.0308   0.0538  noise
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
== precision
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.3907    0.3907   +0.0000   0.0046  noise
kang_B                3    0.2006    0.2926   +0.0920   0.0869  noise
kang_C                3    0.5482    0.5482   +0.0000   0.0055  noise
kang_ctrl             3    0.7273    0.7273   +0.0000   0.0126  noise
kang_stim             3    0.6293    0.7234   +0.0941   0.1611  noise
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

## Finding

- The expected-rate cut removes the seed dependence: called counts are within 1 to 4 cells across seeds on every sample. The valley rule had a 3.7x spread on stim and a 7x spread on brain.
- It is not a gain in F1 or precision. The helper says noise on all five samples (FAIL) because the valley rule's mean is built from a good seed and a bad seed with a sd of 0.05 to 0.16. The aim is a stable output, not a higher mean.
- The valley rule's mean recall on stim is higher (0.54 against 0.37) at lower precision (0.63 against 0.72), because one seed called 22% of cells.
- Ranking (AUC, AP) is unchanged by construction.

## Not verified

- Kang labels are demuxlet SNG/DBL calls and miss same-donor doublets; precision and recall are against those labels only. Brain has no truth, so only called counts are shown.
- The expected rate is a user input (default 6%). A library with a very different true rate will under or over call. `--threshold estimate` was not tested on classifier scores.
- Not tested: a probability-scale valley rule (for example requiring a minimum mass on both sides), HAEC lanes, SHARE-seq mixes with the new rule.
- Three seeds; the valley flips on some seeds only, so the spread comes from seeds 0 and 2 on Kang B and seed 2 on stim and brain.
