# scRNA: automatic number of PCs and HVGs (negative result, not implemented)

The `--select-pcs asymptote` / `--n-dims auto-asymptote` option measured here was removed again (it is in git history, commit 16abd76 of `feat/scrna-pcs-hvg-auto`); `scRNA` keeps `none|elbow|jackstraw|both`. Numbers below are from that commit; `scrna_auto_bench.py` needs it to reproduce.

Question: can `scRNA` pick `--n-pcs` / `--n-hvg` instead of the fixed 50 / 2000? Implemented step: `--select-pcs asymptote`
(first PC within 0.1 of the scree plateau, at least 3; the rule of `scDoublet-rna --n-pcs auto-asymptote`), stored in
`uns/pca_n_pcs_asymptote` and printed to stderr, used downstream with `--n-dims auto-asymptote` (scNeighbors, scEval, scWNN).
`X_pca` keeps all 50 columns, and a run without the flag is byte-identical to master (`diff -r` of the stores and stderr, shareseq).
No `--n-hvg auto` was added: see below.

Setup: `-p 4` on deep19 (shared, load 25-70), scNeighbors `-k 15` exact, scCluster Leiden resolution 1, 10 restarts, seed 0.
ARI/NMI of the Leiden clusters against the labels (sklearn on labelled cells; `scEval` gave the same numbers on the shareseq check).
Inputs and driver: `scrna_auto_prep.py`, `scrna_auto_bench.py` (dogma LLL_CTRL GExp; bmmc: random 20 000 of 69 249 cells, `layers/counts`, `cell_type`;
shareseq brain RNA counts with its `celltype`, 3 264 labelled of 3 998 cells; brain10k Azimuth `coarse_cell_type`; haec lane3 and dogma have no cell-type labels).

## PCs chosen and clustering quality (2000 HVG)

| Dataset (cells) | Rule | PCs | ARI | NMI | ARI vs old clusters |
|---|---|---|---|---|---|
| shareseq brain (3998) | old (50) | 50 | 0.668 | 0.762 | 1 |
| | elbow | 16 | 0.541 | 0.702 | 0.61 |
| | **asymptote** | 20 | 0.654 | 0.747 | 0.74 |
| brain10k (10045) | old (50) | 50 | 0.252 | 0.502 | 1 |
| | elbow | 6 | 0.152 | 0.471 | 0.24 |
| | **asymptote** | 11 | 0.221 | 0.499 | 0.29 |
| bmmc 20k | old (50) | 50 | 0.504 | 0.715 | 1 |
| | elbow | 12 | 0.448 | 0.683 | 0.60 |
| | **asymptote** | 16 | 0.451 | 0.700 | 0.68 |
| dogma LLL_CTRL (8266) | elbow / **asymptote** | 5 / 15 | - | - | 0.30 / 0.60 |
| haec lane3 (6428) | elbow / **asymptote** | 10 / 14 | - | - | 0.63 / 0.65 |

Fixed counts on the old store, ARI (10 / 20 / 30 / 50 PCs): shareseq 0.437 / 0.654 / 0.698 / 0.668; brain10k 0.214 / 0.287 / 0.260 / 0.252; bmmc 0.374 / 0.444 / 0.457 / 0.504.
So the label-optimal count varies (20 on brain10k, 50 on bmmc, 30 on shareseq) and the asymptote lands at 11-20 everywhere.

## HVG count (asymptote PCs vs 50 PCs)

ARI: shareseq 1000 / 2000 / 3000 / 5000 HVG with 50 PCs: 0.684 / 0.668 / 0.698 / 0.693; brain10k 0.269 / 0.252 / 0.271 / 0.231; bmmc 0.554 / 0.504 / 0.457 / 0.443.
The best HVG count differs per dataset and the differences (up to 0.1 ARI on bmmc, in the opposite direction on shareseq) are within what Leiden resolution and seed change. No data-derived rule that is defensible was found, so `--n-hvg` stays a number (default 2000).
Runtime of `scRNA` grows steeply with HVGs (brain10k 11 s at 1000, 16 s at 2000, 23 s at 3000, 50 s at 5000; bmmc 6 / 13 / 19 / 39 s).

## Runtime

scRNA with `--select-pcs asymptote` costs nothing measurable (a few ms; brain10k 13.5 s vs 15.6 s, load noise). scNeighbors is 2-3x faster with 11-20 PCs than with 50
(brain10k 0.76 s vs 2.39 s, bmmc 2.8 s vs 7.0 s), small against the scRNA step.

## Conclusion

The asymptote choice is stable and cheap but gives equal or lower agreement with labels than the 50-PC default on all three labelled sets
(ARI -0.014 / -0.031 / -0.053, NMI -0.015 / -0.003 / -0.015), so it was not made the default and, as there was no gain, not kept as an option either. The elbow is too aggressive (5-16 PCs). `--n-hvg auto` is not implemented.
