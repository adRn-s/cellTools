# `--score classifier` with scDblFinder-style refits

Follow-up to card #79. The OSCA chapter (section 8.3.2) says scDblFinder trains its classifier on putative calls and refines it iteratively. Ours trained
once with every observed cell as the "real" class, so real doublets were taught as real. New opt-in flag `--classifier-iter N`: after the first fit, the top
`ceil(expected_doublet_rate * n)` observed cells by out-of-fold probability leave the training set (they are still scored), and the model is refit; N times.
Simulated rows always train. Script `doublet_classifier_iter.py`, TSV `doublet_classifier_iter.tsv`; Kang 2018 PBMC lanes A, B, C, ctrl, stim and the two
SHARE-seq mixes; seeds 0, 1, 2; `-p 4`; `--threshold auto` (expected-rate cut). Unit test `gbm::tests::excluded_rows_do_not_train`.

Label limits: Kang labels are demuxlet calls and miss same-donor doublets (about 1 in 8 with 8 donors, 17% with 6). SHARE-seq truth is the human UMI
fraction band 0.2 to 0.8 at 200 UMI or more (GM12878+3T3 has 17 positives, K562+Raw264.7 is ambiguous). HAEC DBL fractions of 67%, 61% and 35% are unexplained
and HAEC was not run here.

## Result

Baseline `classifier` (no refit) against `classifier_iter1` and `classifier_iter2`, run through `tuning_gain_check.py` (rule 2 of `tuning_stopping_rule.md`).
Verdict: **FAIL on every metric and both N**. Opt-in only, default unchanged (`--score knn`).

- AUC: noise on 13 of 14 comparisons; one gain (kang_ctrl, iter2, +0.002).
- AP: gains on Kang ctrl (+0.020, +0.024) and stim (+0.013, +0.020); losses on Kang A (-0.047, -0.051), and with 2 refits also Kang B (-0.023) and GM12878+3T3 (-0.054).
- F1: noise everywhere except stim with 2 refits (+0.009).
- The refit does not fix the failures seen on SHARE-seq (GM12878+3T3 AUC stays about 0.32, K562+Raw264.7 about 0.52) or the Kang gap to library size.

Full helper output:

```
=== classifier -> classifier_iter1  metric=auc
dataset               n      base      cand      diff       sd  verdict
GM12878_3T3           3    0.3260    0.3171   -0.0089   0.0363  noise
K562_Raw264.7         3    0.5177    0.5212   +0.0035   0.0079  noise
kang_A                3    0.8341    0.8338   -0.0003   0.0049  noise
kang_B                3    0.7731    0.7749   +0.0018   0.0068  noise
kang_C                3    0.8285    0.8287   +0.0002   0.0019  noise
kang_ctrl             3    0.9038    0.9056   +0.0018   0.0010  noise
kang_stim             3    0.9095    0.9105   +0.0010   0.0008  noise
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
=== classifier -> classifier_iter1  metric=ap
dataset               n      base      cand      diff       sd  verdict
GM12878_3T3           3    0.1213    0.1144   -0.0069   0.0113  noise
K562_Raw264.7         3    0.0748    0.0756   +0.0008   0.0020  noise
kang_A                3    0.5134    0.4662   -0.0472   0.0191  loss
kang_B                3    0.3187    0.3057   -0.0130   0.0213  noise
kang_C                3    0.5452    0.5513   +0.0061   0.0114  noise
kang_ctrl             3    0.6169    0.6372   +0.0203   0.0085  gain
kang_stim             3    0.6174    0.6306   +0.0131   0.0021  gain
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
=== classifier -> classifier_iter1  metric=f1
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4896    0.4813   -0.0083   0.0063  loss
kang_B                3    0.3850    0.3888   +0.0037   0.0068  noise
kang_C                3    0.5769    0.5779   +0.0010   0.0061  noise
kang_ctrl             3    0.5023    0.5034   +0.0012   0.0088  noise
kang_stim             3    0.4926    0.4968   +0.0042   0.0029  noise
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
=== classifier -> classifier_iter2  metric=auc
dataset               n      base      cand      diff       sd  verdict
GM12878_3T3           3    0.3260    0.3279   +0.0019   0.0404  noise
K562_Raw264.7         3    0.5177    0.5259   +0.0082   0.0068  noise
kang_A                3    0.8341    0.8346   +0.0005   0.0037  noise
kang_B                3    0.7731    0.7732   +0.0001   0.0068  noise
kang_C                3    0.8285    0.8293   +0.0008   0.0019  noise
kang_ctrl             3    0.9038    0.9059   +0.0021   0.0010  gain
kang_stim             3    0.9095    0.9110   +0.0014   0.0007  noise
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
=== classifier -> classifier_iter2  metric=ap
dataset               n      base      cand      diff       sd  verdict
GM12878_3T3           3    0.1213    0.0674   -0.0539   0.0421  loss
K562_Raw264.7         3    0.0748    0.0768   +0.0020   0.0020  noise
kang_A                3    0.5134    0.4621   -0.0513   0.0247  loss
kang_B                3    0.3187    0.2953   -0.0234   0.0143  loss
kang_C                3    0.5452    0.5494   +0.0042   0.0114  noise
kang_ctrl             3    0.6169    0.6404   +0.0235   0.0093  gain
kang_stim             3    0.6174    0.6375   +0.0200   0.0048  gain
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
=== classifier -> classifier_iter2  metric=f1
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4896    0.4834   -0.0062   0.0063  noise
kang_B                3    0.3850    0.3884   +0.0034   0.0062  noise
kang_C                3    0.5769    0.5728   -0.0041   0.0097  noise
kang_ctrl             3    0.5023    0.5047   +0.0025   0.0088  noise
kang_stim             3    0.4926    0.5012   +0.0086   0.0007  gain
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

## Reading

The one-pass "real doublets are taught as real" gap is not what limits the classifier: removing the top 6% of observed cells from the real class does not
move AUC or F1. The depth effect from `doublet_classifier_nolib.md` (library size carries the Kang gain and inverts on shallow-barcode positives) is the
larger factor. Mixed AP gains and losses by lane are not a basis for changing anything.

## Not verified

- I did not read the scDblFinder source. The exclusion rule (drop the top expected-rate fraction of observed cells from training) is my reading of the chapter's "refined by training a classifier on putative calls", not a copy of its algorithm. Its stopping rule, its choice of putative set size and whether it relabels or excludes are unchecked.
- scDblFinder's other features (distance to nearest real cell, cluster rate and size, `cxds` co-expression score) are still not implemented, so this is not a full reproduction.
- HAEC lanes; `--classifier-iter` combined with `--classifier-no-lib`; N above 2; `--threshold estimate` on classifier scores.
- Which label set matches real doublets (demuxlet misses same-donor doublets).
