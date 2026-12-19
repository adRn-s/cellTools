# `cellDoublet-rna` `--sim-mode cross-cluster` on Kang 2018 PBMC

Hypothesis: simulated doublets drawn only from pairs of different clusters (as scDblFinder does) rank observed cells better than
simulated doublets from any two cells. Result: no. Gains on the batch 1 lanes are within noise or small; the batch 2 lanes lose.
The default stays `random`.

## Setup

- Data as in `doublet_kang_pbmc.md` (GSE96583, samples A, B, C, ctrl, stim; demuxlet `multiplets` labels, ambs dropped). QC and RNA
  stores from `cellQC-rna-rs` and `cellRNA-rs` at defaults, shared with that run's workflow.
- `cellDoublet-rna-rs --threshold auto`, seeds 0, 1, 2, `-p 4`, two settings:
  - `random` (default, baseline): pairs of any two observed cells.
  - `cross-cluster` (candidate, `--sim-mode cross-cluster`): Leiden (resolution 1, seeded by `--seed`) on the observed kNN graph in the
    same PC space the scores use. k is the tool's `default_n_neighbors` for the sample, 30 to 60. That gives 9 to 13 clusters per run.
    Each simulated pair is a uniform observed cell `a` and a uniform observed cell `b` outside `a`'s cluster. The Bayes score, kNN and
    threshold code are unchanged.
- Helper: `doublet_kang_xclust.py` (imports `score_rows` and `prep_sample` from `doublet_kang_pbmc.py`) writes `doublet_kang_xclust.tsv`
  (dataset, setting, seed, value, metric; auc, ap, called, precision, recall, f1). Verdicts: `tuning_gain_check.py` on auc, ap, f1.
- Labels only score the output. Demuxlet cannot see same-donor doublets (about 1 in 8 true doublets with 8 donors), so recall is a
  lower bound and AUC and AP are against an incomplete truth. Ambiguous (ambs) cells are dropped, 4% (batch 2) and 12% (batch 1) of cells.

Commands:

```
CELLTOOLS_DATA=<data dir> python docs/benchmarks/doublet_kang_xclust.py WORKDIR --bin-dir <release dir> -p 4
python docs/benchmarks/tuning_gain_check.py docs/benchmarks/doublet_kang_xclust.tsv --baseline random --candidate cross-cluster --where metric=auc
```

(same for `ap` and `f1`)

## Results: mean over seeds 0, 1, 2

| sample | AUC random | AUC cross-cluster | AP random | AP cross-cluster | scDblFinder AP (`doublet_kang_pbmc.md`) |
|---|---|---|---|---|---|
| A | 0.818 | 0.817 | 0.376 | 0.381 | 0.54 |
| B | 0.750 | 0.751 | 0.210 | 0.212 | 0.44 |
| C | 0.814 | 0.814 | 0.413 | 0.424 | 0.58 |
| ctrl | 0.897 | 0.883 | 0.621 | 0.611 | 0.70 |
| stim | 0.880 | 0.860 | 0.597 | 0.573 | 0.70 |

Random column values match `doublet_kang_pbmc.md` (same settings), so the baseline reproduces.

## Helper output

`python docs/benchmarks/tuning_gain_check.py docs/benchmarks/doublet_kang_xclust.tsv --baseline random --candidate cross-cluster --where metric=auc`

```
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.8180    0.8169   -0.0010   0.0033  noise
kang_B                3    0.7504    0.7514   +0.0010   0.0050  noise
kang_C                3    0.8139    0.8137   -0.0002   0.0019  noise
kang_ctrl             3    0.8965    0.8828   -0.0137   0.0028  loss
kang_stim             3    0.8800    0.8603   -0.0197   0.0024  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

`... --where metric=ap`

```
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.3761    0.3808   +0.0046   0.0133  noise
kang_B                3    0.2100    0.2120   +0.0020   0.0125  noise
kang_C                3    0.4133    0.4238   +0.0106   0.0049  gain
kang_ctrl             3    0.6210    0.6110   -0.0100   0.0081  loss
kang_stim             3    0.5973    0.5734   -0.0238   0.0057  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

`... --where metric=f1`

```
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4000    0.3996   -0.0004   0.0093  noise
kang_B                3    0.2675    0.2788   +0.0112   0.0090  noise
kang_C                3    0.4828    0.4906   +0.0078   0.0067  noise
kang_ctrl             3    0.5079    0.5184   +0.0105   0.0049  gain
kang_stim             3    0.5087    0.5106   +0.0019   0.0059  noise
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

Verdicts as printed: auc FAIL, ap FAIL, f1 FAIL. PASS needs at least 2 gains and no loss.

## Finding

- AUC: no gain on any sample. Loss on ctrl (-0.014) and stim (-0.020).
- AP: one gain (C, +0.011). Losses on ctrl (-0.010) and stim (-0.024). A and B are noise.
- F1: one gain (ctrl, +0.011). No loss. Not enough for PASS.
- Gap to scDblFinder AP (values from `doublet_kang_pbmc.md`, two decimals, so each is ±0.005):

  | sample | gap random | gap cross-cluster | gap closed |
  |---|---|---|---|
  | A | 0.164 | 0.159 | 3% |
  | B | 0.230 | 0.228 | 1% |
  | C | 0.167 | 0.156 | 6% |
  | ctrl | 0.079 | 0.089 | -13% (gap widens) |
  | stim | 0.103 | 0.127 | -23% (gap widens) |

  Cross-cluster closes at most 6% of the AP gap on the batch 1 lanes and widens it on the batch 2 lanes. The gap to scDblFinder is not
  explained by the choice of simulated pairs.
- Threshold: all 30 runs (both settings) hit the `--threshold auto` expected-rate fallback (no valley in the simulated scores). The
  `called`, `precision`, `recall` and `f1` columns therefore reflect the rate fallback, not a fitted cut. The AUC and AP comparisons do
  not depend on the threshold.
- Cluster count is a side effect of Leiden resolution 1 on each sample's kNN graph (9 to 13). Not tuned.

## Not verified

- One dataset family: Kang 2018 PBMC, 8 donors, 5 samples. No other tissue or chemistry.
- Clustering choice: Leiden at resolution 1 on the default kNN. No ablation of resolution or cluster count was run. A different
  clustering (coarser or finer, or k-means) could change the result.
- No rerun of scDblFinder. Its AP values are taken from `doublet_kang_pbmc.md`, rounded to two decimals.
- Labels: demuxlet misses same-donor doublets (about 1 in 8 true doublets), ambs are dropped, so AUC and AP are against an incomplete truth.
- No check of the threshold choice: all runs used the expected-rate fallback, so no valley-based threshold was tested in this mode.
