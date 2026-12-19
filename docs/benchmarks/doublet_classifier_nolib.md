# `--score classifier` without the library-size feature

Item 3 of card #79. The classifier features are the simulated-neighbour fraction at k = 5, 10, 20, 40, ln library size, and the first 5 PCs.
`doublet_shareseq_clf.md` found the GM12878+3T3 positives are shallow barcodes, so the library-size feature inverts the ranking there. New opt-in flag
`--classifier-no-lib` drops that feature (4 + 5 = 9 features instead of 10). Script `doublet_classifier_nolib.py`, TSV `doublet_classifier_nolib.tsv`;
Kang 2018 PBMC lanes A, B, C, ctrl, stim and the two SHARE-seq mixes; seeds 0, 1, 2; `-p 4`; `--threshold auto` (expected-rate cut for the classifier).

Label limits: Kang labels are demuxlet calls and miss same-donor doublets (about 1 in 8 with 8 donors, 17% with 6). SHARE-seq truth is the human UMI
fraction band 0.2 to 0.8 at 200 UMI or more: GM12878+3T3 has 17 positives of 3730 barcodes, K562+Raw264.7 has 613 and a smeared peak, so its truth is ambiguous.

| sample | metric | knn | classifier | classifier, no library size |
|---|---|---|---|---|
| kang_A | auc | 0.818 | 0.834 | 0.806 |
| kang_A | ap | 0.376 | 0.513 | 0.293 |
| kang_A | f1 | 0.400 | 0.490 | 0.364 |
| kang_B | auc | 0.750 | 0.773 | 0.745 |
| kang_B | ap | 0.210 | 0.319 | 0.173 |
| kang_B | f1 | 0.268 | 0.385 | 0.259 |
| kang_C | auc | 0.814 | 0.828 | 0.806 |
| kang_C | ap | 0.413 | 0.545 | 0.363 |
| kang_C | f1 | 0.483 | 0.577 | 0.441 |
| kang_ctrl | auc | 0.897 | 0.904 | 0.892 |
| kang_ctrl | ap | 0.621 | 0.617 | 0.561 |
| kang_ctrl | f1 | 0.508 | 0.502 | 0.452 |
| kang_stim | auc | 0.880 | 0.910 | 0.878 |
| kang_stim | ap | 0.597 | 0.617 | 0.529 |
| kang_stim | f1 | 0.509 | 0.493 | 0.441 |
| GM12878_3T3 | auc | 0.864 | 0.326 | 0.906 |
| GM12878_3T3 | ap | 0.129 | 0.121 | 0.112 |
| K562_Raw264.7 | auc | 0.475 | 0.518 | 0.577 |
| K562_Raw264.7 | ap | 0.064 | 0.075 | 0.077 |

## Helper output (`tuning_gain_check.py`, baseline `classifier`, candidate `classifier_nolib`)

```
== auc
dataset               n      base      cand      diff       sd  verdict
GM12878_3T3           3    0.3260    0.9063   +0.5803   0.0343  gain
K562_Raw264.7         3    0.5177    0.5767   +0.0590   0.0062  gain
kang_A                3    0.8341    0.8058   -0.0283   0.0037  loss
kang_B                3    0.7731    0.7451   -0.0280   0.0068  loss
kang_C                3    0.8285    0.8060   -0.0225   0.0036  loss
kang_ctrl             3    0.9038    0.8920   -0.0117   0.0011  loss
kang_stim             3    0.9095    0.8777   -0.0318   0.0015  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
== ap
dataset               n      base      cand      diff       sd  verdict
GM12878_3T3           3    0.1213    0.1123   -0.0090   0.0243  noise
K562_Raw264.7         3    0.0748    0.0768   +0.0020   0.0020  noise
kang_A                3    0.5134    0.2931   -0.2203   0.0067  loss
kang_B                3    0.3187    0.1733   -0.1453   0.0117  loss
kang_C                3    0.5452    0.3632   -0.1820   0.0162  loss
kang_ctrl             3    0.6169    0.5606   -0.0563   0.0075  loss
kang_stim             3    0.6174    0.5294   -0.0881   0.0060  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

```
== f1 (Kang only)
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4896    0.3637   -0.1260   0.0131  loss
kang_B                3    0.3850    0.2594   -0.1256   0.0062  loss
kang_C                3    0.5769    0.4407   -0.1362   0.0229  loss
kang_ctrl             3    0.5023    0.4523   -0.0500   0.0088  loss
kang_stim             3    0.4926    0.4409   -0.0517   0.0053  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

## Finding

- Dropping the feature fixes the inversion: GM12878+3T3 AUC goes from 0.326 to 0.906 (knn 0.864), K562 from 0.518 to 0.577. This confirms the depth diagnosis in `doublet_shareseq_clf.md`.
- It removes the Kang gain: AP falls on 5 of 5 lanes (lane A 0.513 to 0.293, below `knn` at 0.376), AUC and F1 also fall on 5 of 5. Most of the Kang AP gain of `classifier` over `knn` therefore comes from library size.
- Both results depend on the labels. The SHARE-seq positives are shallower than the negatives (median 343 against 1510 UMI on GM12878+3T3); depth of the Kang labelled doublets was not measured here, but the feature helps on those labels.
- The default stays `knn`. The classifier is not a clear improvement either with or without the feature.

## Not verified

- Which label set matches real doublets in other data. A simulated doublet has the summed depth of its parents, so the feature is right for real doublets that are deeper; no dataset here has independent doublet truth with controlled depth.
- HAEC lanes were not rerun with `--classifier-no-lib`.
- AP on both SHARE-seq mixes is 0.06 to 0.13 with 17 and 613 positives; the helper says noise.
- Other feature subsets (for example PCs only) and the classifier settings were not tuned.
- Three seeds.
