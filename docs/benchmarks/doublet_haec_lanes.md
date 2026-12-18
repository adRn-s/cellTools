# Doublet tools on all seven HAEC lanes, `--threshold estimate` against `auto`

Data (not committed): HAEC multiome lanes 1-7 (GSE228428, hg38, 6 pooled donors; demuxlet SNG/DBL calls, AMB dropped). Script
`doublet_haec_lanes.py` (helpers in `doublet_gaps_common.py`), results `doublet_haec_lanes.tsv` (dataset, setting, seed, value, metric).
Labels only score the output.

Setup per lane: `scQC-rna` and `scRNA` from the filtered `.h5` (lanes 1, 2, 4-7 have no matrix.mtx), 5 kb ATAC tiles from the fragments with the
filtered barcodes as cells, then `scDoublet-rna` and `scDoublet-atac` at the defaults, `--threshold auto` or `--threshold estimate`, seeds 0, 1
and 2, `-p 4`. `scDoublet-multiome --mode any` combines the two score files of the same run. AUC and AP do not depend on the threshold; the
tables give the mean over the three seeds (largest AUC seed sd 0.0095).

Limits of the labels: demuxlet finds no same-donor doublets (about 17% of true doublets with 6 donors), so recall is a lower bound and
precision counts some true doublets as errors. The DBL fraction of lane 3 (35%) is unexplained; lanes 1 and 2 are 67% and 61% DBL, which no
doublet rate explains. AP of a random ranking equals the DBL fraction.

## Ranking (gap b: `scDoublet-multiome` on all lanes)

DBL fraction is that of the RNA store (the ATAC store has more cells on lanes 3-7; ATAC DBL fractions are 67%, 61%, 35%, 26%, 28%, 37%, 37%).

| lane | DBL fraction | cells | RNA AUC / AP | ATAC AUC / AP | multiome AUC / AP |
|---|---|---|---|---|---|
| 1 | 67% | 3246 RNA, 3249 ATAC | 0.651 / 0.82 | 0.576 / 0.77 | 0.623 / 0.81 |
| 2 | 61% | 5682 RNA, 5706 ATAC | 0.639 / 0.77 | 0.584 / 0.72 | 0.622 / 0.76 |
| 3 | 35% | 6428 RNA, 6581 ATAC | 0.550 / 0.51 | 0.568 / 0.45 | 0.551 / 0.49 |
| 4 | 25% | 4706 RNA, 5036 ATAC | 0.492 / 0.38 | 0.529 / 0.35 | 0.496 / 0.36 |
| 5 | 25% | 3918 RNA, 5152 ATAC | 0.615 / 0.48 | 0.656 / 0.49 | 0.656 / 0.52 |
| 6 | 32% | 3497 RNA, 4810 ATAC | 0.521 / 0.47 | 0.557 / 0.48 | 0.545 / 0.50 |
| 7 | 36% | 4134 RNA, 4666 ATAC | 0.575 / 0.53 | 0.592 / 0.54 | 0.580 / 0.54 |

- Lane 3 reproduces the earlier numbers (RNA AUC 0.55, 386 calls and precision 0.86 at `auto`).
- AUC runs from 0.49 to 0.66. RNA is at chance on lane 4 (0.49) and weak elsewhere (0.52-0.65). ATAC is better than RNA on lanes 3-7 by 0.02-0.04
  and worse on lanes 1-2. Lanes 1 and 2 have the highest AUC and the majority DBL class; the label set is the least trustworthy there.
- `scDoublet-multiome` is between the two modalities on lanes 1-4, 6 and 7 and equal to ATAC on lane 5 (0.656): it does not beat the better modality
  on any lane.

## `--threshold estimate` against `auto` (gap d: HAEC lanes 1-7, RNA and ATAC)

| dataset | called auto / estimate | precision auto / estimate | recall auto / estimate | F1 auto / estimate |
|---|---|---|---|---|
| lane1_rna | 193 / 922 | 0.98 / 0.89 | 0.09 / 0.38 | 0.16 / 0.53 |
| lane1_atac | 193 / 193 | 0.95 / 0.95 | 0.08 / 0.08 | 0.15 / 0.15 |
| lane1_multiome | 324 / 934 | 0.96 / 0.88 | 0.14 / 0.38 | 0.25 / 0.53 |
| lane2_rna | 338 / 1459 | 0.98 / 0.83 | 0.10 / 0.35 | 0.17 / 0.49 |
| lane2_atac | 336 / 336 | 0.93 / 0.93 | 0.09 / 0.09 | 0.16 / 0.16 |
| lane2_multiome | 559 / 1496 | 0.95 / 0.83 | 0.15 / 0.36 | 0.26 / 0.50 |
| lane3_rna | 386 / 849 | 0.86 / 0.68 | 0.15 / 0.26 | 0.25 / 0.37 |
| lane3_atac | 375 / 375 | 0.69 / 0.69 | 0.11 / 0.11 | 0.19 / 0.19 |
| lane3_multiome | 593 / 968 | 0.74 / 0.64 | 0.19 / 0.27 | 0.30 / 0.38 |
| lane4_rna | 282 / 438 | 0.74 / 0.59 | 0.18 / 0.22 | 0.29 / 0.32 |
| lane4_atac | 290 / 290 | 0.58 / 0.58 | 0.13 / 0.13 | 0.21 / 0.21 |
| lane4_multiome | 461 / 590 | 0.62 / 0.54 | 0.22 / 0.25 | 0.32 / 0.34 |
| lane5_rna | 235 / 455 | 0.84 / 0.65 | 0.20 / 0.30 | 0.32 / 0.41 |
| lane5_atac | 296 / 1389 | 0.81 / 0.46 | 0.17 / 0.44 | 0.28 / 0.45 |
| lane5_multiome | 427 / 1507 | 0.81 / 0.46 | 0.24 / 0.48 | 0.38 / 0.47 |
| lane6_rna | 208 / 322 | 0.92 / 0.74 | 0.17 / 0.21 | 0.29 / 0.33 |
| lane6_atac | 273 / 733 | 0.84 / 0.52 | 0.13 / 0.21 | 0.23 / 0.30 |
| lane6_multiome | 362 / 856 | 0.85 / 0.52 | 0.17 / 0.25 | 0.29 / 0.34 |
| lane7_rna | 248 / 481 | 0.89 / 0.73 | 0.15 / 0.24 | 0.26 / 0.36 |
| lane7_atac | 270 / 815 | 0.89 / 0.59 | 0.14 / 0.28 | 0.24 / 0.38 |
| lane7_multiome | 356 / 963 | 0.87 / 0.57 | 0.18 / 0.32 | 0.30 / 0.41 |

On the ATAC stores of lanes 1-4 `estimate` returns the same calls as `auto`. On the other 17 rows it calls 1.3-4.8 times as many cells.

### `tuning_gain_check.py`, baseline `auto`, candidate `estimate`, 3 seeds per row

F1:

```
dataset               n      base      cand      diff       sd  verdict
lane1_atac            3    0.1548    0.1548   +0.0000   0.0035  noise
lane1_multiome        3    0.2488    0.5304   +0.2816   0.0085  gain
lane1_rna             3    0.1596    0.5285   +0.3689   0.0066  gain
lane2_atac            3    0.1641    0.1641   +0.0000   0.0014  noise
lane2_multiome        3    0.2623    0.4992   +0.2369   0.0058  gain
lane2_rna             3    0.1744    0.4947   +0.3203   0.0049  gain
lane3_atac            3    0.1937    0.1937   +0.0000   0.0077  noise
lane3_multiome        3    0.3038    0.3783   +0.0745   0.0086  gain
lane3_rna             3    0.2513    0.3713   +0.1199   0.0083  gain
lane4_atac            3    0.2139    0.2139   +0.0000   0.0013  noise
lane4_multiome        3    0.3238    0.3381   +0.0142   0.0017  gain
lane4_rna             3    0.2878    0.3196   +0.0318   0.0042  gain
lane5_atac            3    0.2767    0.4503   +0.1736   0.0128  gain
lane5_multiome        3    0.3750    0.4692   +0.0941   0.0117  gain
lane5_rna             3    0.3231    0.4071   +0.0840   0.0059  gain
lane6_atac            3    0.2257    0.3037   +0.0780   0.0052  gain
lane6_multiome        3    0.2896    0.3428   +0.0533   0.0046  gain
lane6_rna             3    0.2884    0.3316   +0.0432   0.0027  gain
lane7_atac            3    0.2426    0.3803   +0.1377   0.0049  gain
lane7_multiome        3    0.2974    0.4117   +0.1143   0.0058  gain
lane7_rna             3    0.2559    0.3594   +0.1036   0.0045  gain
PASS
```

Precision and recall:

```
### precision
dataset               n      base      cand      diff       sd  verdict
lane1_atac            3    0.9483    0.9483   +0.0000   0.0225  noise
lane1_multiome        3    0.9588    0.8827   -0.0761   0.0174  loss
lane1_rna             3    0.9792    0.8866   -0.0926   0.0092  loss
lane2_atac            3    0.9295    0.9295   +0.0000   0.0063  noise
lane2_multiome        3    0.9451    0.8285   -0.1166   0.0058  loss
lane2_rna             3    0.9774    0.8323   -0.1451   0.0089  loss
lane3_atac            3    0.6933    0.6933   +0.0000   0.0277  noise
lane3_multiome        3    0.7437    0.6407   -0.1030   0.0185  loss
lane3_rna             3    0.8575    0.6770   -0.1806   0.0069  loss
lane4_atac            3    0.5832    0.5832   +0.0000   0.0017  noise
lane4_multiome        3    0.6161    0.5394   -0.0767   0.0090  loss
lane4_rna             3    0.7435    0.5891   -0.1544   0.0173  loss
lane5_atac            3    0.8061    0.4566   -0.3495   0.0132  loss
lane5_multiome        3    0.8142    0.4567   -0.3575   0.0120  loss
lane5_rna             3    0.8424    0.6459   -0.1964   0.0167  loss
lane6_atac            3    0.8425    0.5173   -0.3252   0.0194  loss
lane6_multiome        3    0.8501    0.5247   -0.3254   0.0189  loss
lane6_rna             3    0.9216    0.7440   -0.1775   0.0206  loss
lane7_atac            3    0.8949    0.5916   -0.3033   0.0172  loss
lane7_multiome        3    0.8670    0.5734   -0.2936   0.0116  loss
lane7_rna             3    0.8883    0.7298   -0.1585   0.0091  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
### recall
dataset               n      base      cand      diff       sd  verdict
lane1_atac            3    0.0843    0.0843   +0.0000   0.0019  noise
lane1_multiome        3    0.1430    0.3792   +0.2362   0.0065  gain
lane1_rna             3    0.0869    0.3765   +0.2896   0.0066  gain
lane2_atac            3    0.0900    0.0900   +0.0000   0.0008  noise
lane2_multiome        3    0.1522    0.3573   +0.2050   0.0070  gain
lane2_rna             3    0.0957    0.3520   +0.2562   0.0063  gain
lane3_atac            3    0.1126    0.1126   +0.0000   0.0045  noise
lane3_multiome        3    0.1909    0.2684   +0.0775   0.0077  gain
lane3_rna             3    0.1472    0.2558   +0.1085   0.0073  gain
lane4_atac            3    0.1310    0.1310   +0.0000   0.0009  noise
lane4_multiome        3    0.2196    0.2462   +0.0266   0.0013  gain
lane4_rna             3    0.1784    0.2193   +0.0409   0.0026  gain
lane5_atac            3    0.1670    0.4443   +0.2773   0.0140  gain
lane5_multiome        3    0.2436    0.4824   +0.2387   0.0119  gain
lane5_rna             3    0.1999    0.2973   +0.0974   0.0036  gain
lane6_atac            3    0.1303    0.2149   +0.0846   0.0030  gain
lane6_multiome        3    0.1745    0.2546   +0.0801   0.0026  gain
lane6_rna             3    0.1710    0.2134   +0.0424   0.0029  gain
lane7_atac            3    0.1403    0.2802   +0.1399   0.0029  gain
lane7_multiome        3    0.1795    0.3211   +0.1417   0.0039  gain
lane7_rna             3    0.1495    0.2385   +0.0890   0.0041  gain
PASS
```

F1 PASSes (17 gains, 4 noise, no loss) because recall rises faster than precision falls. Precision FAILs: it falls on all 17 rows where the calls
change, by 0.08-0.36 (ATAC lanes 5-7: 0.81-0.89 to 0.46-0.59). Recall PASSes (17 gains, 4 noise). AUC is identical by construction. The gain is the lane's DBL fraction showing
through the labels (lanes 1 and 2 are 61-67% DBL, so calling more cells helps against these labels whatever it picks). On lanes 3-7 (25-37% DBL)
the F1 gain is 0.01-0.17 for 0.08-0.36 less precision. `--threshold estimate` stays opt-in and no default changes: a PASS on one metric with a
FAIL on another is not the evidence the rule asks for.

## Not verified

- Truth is demuxlet only. No same-donor doublets are labelled, and the 35%, 61% and 67% DBL fractions are unexplained, so F1, precision and recall
  here measure agreement with demuxlet, not with the true doublets.
- Whether the RNA and ATAC stores of a lane hold the same cells: the ATAC store has more cells on lanes 3-7 (e.g. lane 3: 6581 against 6428).
  How `scDoublet-multiome` joins the two score files (intersection or union) was not checked.
- Seeds only vary the tools' random state (simulation, neighbours); the lane data are fixed, so the sd does not cover lane-to-lane variation.
- No comparison against another detector; AUC 0.5-0.65 only says these defaults rank weakly against demuxlet labels.
- The 5 kb tile size and the filtered-barcode cell lists were not varied.
