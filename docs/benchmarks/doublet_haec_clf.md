# `cellDoublet-rna --score classifier` on the HAEC multiome lanes (RNA)

Second dataset for the question in `doublet_kang_clf.md`: does `--score classifier` hold up outside Kang 2018 PBMC? Seven HAEC multiome lanes, RNA
only (`cellQC-rna-rs` and `cellRNA-rs` from the filtered .h5, defaults), `--threshold auto`, seeds 0, 1, 2, `-p 4`. Script `doublet_haec_clf.py`,
TSV `doublet_haec_clf.tsv`. Labels: demuxlet SNG/DBL calls, AMB dropped; used only to score the output.

Label limits: demuxlet misses same-donor doublets (about 1 in 8 with 8 donors, 17% with 6). The DBL fractions of lanes 1, 2 and 3 (67%, 61%, 35%)
are unexplained, and the AUC of `knn` is 0.49 to 0.65 (`doublet_haec_lanes.md`), so these labels are a weak test of any ranking.

| lane | cells | DBL | AUC knn / clf | AP knn / clf | F1 knn / clf | called knn / clf |
|---|---|---|---|---|---|---|
| 1 | 3246 | 66.9% | 0.651 / 0.634 | 0.821 / 0.799 | 0.160 / 0.152 | 193 / 195 |
| 2 | 5682 | 60.7% | 0.639 / 0.611 | 0.773 / 0.747 | 0.174 / 0.165 | 338 / 341 |
| 3 | 6428 | 35.0% | 0.550 / 0.552 | 0.507 / 0.474 | 0.251 / 0.218 | 386 / 386 |
| 4 | 4706 | 25.0% | 0.492 / 0.502 | 0.383 / 0.360 | 0.288 / 0.283 | 282 / 576 |
| 5 | 3918 | 25.2% | 0.615 / 0.609 | 0.478 / 0.454 | 0.323 / 0.295 | 235 / 235 |
| 6 | 3497 | 32.1% | 0.521 / 0.536 | 0.475 / 0.465 | 0.288 / 0.273 | 208 / 210 |
| 7 | 4134 | 35.6% | 0.575 / 0.580 | 0.530 / 0.506 | 0.256 / 0.230 | 248 / 248 |

## Helper output (`tuning_gain_check.py`, baseline `knn`)

```
== auc: knn -> classifier
dataset               n      base      cand      diff       sd  verdict
lane1                 3    0.6506    0.6337   -0.0169   0.0031  loss
lane2                 3    0.6385    0.6111   -0.0274   0.0030  loss
lane3                 3    0.5496    0.5519   +0.0023   0.0031  noise
lane4                 3    0.4921    0.5024   +0.0103   0.0048  gain
lane5                 3    0.6148    0.6093   -0.0055   0.0061  noise
lane6                 3    0.5214    0.5358   +0.0143   0.0081  noise
lane7                 3    0.5751    0.5796   +0.0045   0.0034  noise
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```
```
== ap: knn -> classifier
dataset               n      base      cand      diff       sd  verdict
lane1                 3    0.8214    0.7986   -0.0228   0.0026  loss
lane2                 3    0.7728    0.7470   -0.0258   0.0040  loss
lane3                 3    0.5068    0.4743   -0.0325   0.0030  loss
lane4                 3    0.3833    0.3597   -0.0236   0.0022  loss
lane5                 3    0.4776    0.4535   -0.0241   0.0070  loss
lane6                 3    0.4748    0.4646   -0.0102   0.0036  loss
lane7                 3    0.5299    0.5064   -0.0236   0.0026  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```
```
== f1: knn -> classifier
dataset               n      base      cand      diff       sd  verdict
lane1                 3    0.1596    0.1524   -0.0072   0.0033  loss
lane2                 3    0.1744    0.1648   -0.0096   0.0027  loss
lane3                 3    0.2513    0.2184   -0.0329   0.0062  loss
lane4                 3    0.2878    0.2827   -0.0051   0.0225  noise
lane5                 3    0.3231    0.2947   -0.0284   0.0059  loss
lane6                 3    0.2884    0.2726   -0.0159   0.0048  loss
lane7                 3    0.2559    0.2302   -0.0256   0.0023  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

## Finding

- AP is lower with `classifier` on 7 of 7 lanes (-0.010 to -0.033, each beyond the seed sd of at most 0.007). The helper verdict is FAIL on AP and F1
  (6 loss, 1 noise); AUC is 2 loss, 1 gain, 4 noise, FAIL.
- The Kang gain does not carry over here. Whether that is the labels (AUC near 0.5 on lanes 3, 4, 6, 7 for both scores) or the data cannot be told from this test.
- Called cells are unchanged on 6 lanes and double on lane 4 (282 to 576).

## Not verified

- RNA only; multiome and ATAC were not run.
- Truth is demuxlet; lanes 1, 2, 3 have DBL fractions that are not understood, so a loss here may reflect label problems.
- Classifier settings were not tuned for these lanes (same as `doublet_kang_clf.md`).
