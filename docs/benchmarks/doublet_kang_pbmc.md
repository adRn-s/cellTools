# `scDoublet-rna` on Kang 2018 PBMC, with scDblFinder and DoubletFinder

Gap c of `doublet_validation.md` (RNA doublets with cell types and genotype truth), plus two other detectors on the same cells.

Data (not committed, `data/kang2018_pbmc/`, README row added): GSE96583, Kang et al. 2018 (Nat Biotechnol), 10x PBMC from 8 donors.
Batch 1 has three lanes (A, B, C); batch 2 has a control and an IFN-beta stimulated lane. Labels: demuxlet `multiplets` from the authors'
`*.total.tsne.df.tsv.gz` (singlet = 0, doublet = 1, ambs dropped) and their cell types. Scripts: `doublet_kang_pbmc.py` (our tool, TSV
`doublet_kang_pbmc.tsv`), `doublet_kang_external.R` and `doublet_kang_external.py` (scDblFinder, DoubletFinder; TSV `doublet_kang_external.tsv`).
Labels only score the output.

Setup: per sample `scQC-rna` (defaults) and `scRNA` (defaults) from the mtx, then `scDoublet-rna` at defaults with `--threshold auto` or
`--threshold estimate`, seeds 0, 1, 2, `-p 4`. scDblFinder 1.26.9 (R 4.4, xgboost 2.1.4) with `scDblFinder(sce)` and DoubletFinder 2.0.6 (R 4.5,
Seurat 5.5.1, 10 PCs, pN 0.25, pK = maximum of the BCmetric sweep, nExp = 6% of the cells, the expected rate of our tool) run on the cells our
QC kept, same seeds. Means over 3 seeds; the AUC seed sd is at most 0.007 for every tool.

Label limits: demuxlet cannot see same-donor doublets (about 1 in 8 true doublets with 8 donors), so recall is a lower bound and some
precision loss is not an error. Ambiguous (ambs) cells, 4% (batch 2) and 12% (batch 1) of the cells, are dropped. The cell type of a doublet is the cluster the authors
gave its barcode.

## Ranking

AP of a random ranking equals the DBL fraction.

| sample | cells | DBL | ours AUC / AP | scDblFinder AUC / AP | DoubletFinder AUC / AP |
|---|---|---|---|---|---|
| batch 1, lane A | 3252 | 3.7% | 0.818 / 0.38 | 0.820 / 0.54 | 0.816 / 0.34 |
| batch 1, lane B | 3658 | 3.3% | 0.750 / 0.21 | 0.812 / 0.44 | 0.760 / 0.21 |
| batch 1, lane C | 5065 | 6.0% | 0.814 / 0.41 | 0.846 / 0.58 | 0.816 / 0.43 |
| batch 2, control | 13853 | 11.5% | 0.897 / 0.62 | 0.931 / 0.70 | 0.703 / 0.25 |
| batch 2, IFN-beta | 13553 | 11.5% | 0.880 / 0.60 | 0.932 / 0.70 | 0.653 / 0.18 |

- Our tool reaches AUC 0.75-0.90 here against 0.49-0.66 on the HAEC lanes (`doublet_haec_lanes.md`), with the same code. The weak HAEC result
  comes from the HAEC data or labels, not from the tool failing on RNA.
- scDblFinder ranks better than ours on every sample: AUC +0.002 to +0.06, AP +0.08 to +0.23 (lane B AP 0.44 against 0.21; ctrl AUC 0.931
  against 0.897). DoubletFinder equals ours on lanes A-C and is far worse on the large control and stim lanes (AUC 0.70 and 0.65).

## Calls (`--threshold` and the other tools)

| sample | tool | called | precision | recall | F1 |
|---|---|---|---|---|---|
| A | ours, auto | 202 | 0.32 | 0.54 | 0.400 |
| A | ours, estimate | 203 | 0.32 | 0.54 | 0.400 |
| A | scDblFinder | 207 | 0.39 | 0.68 | 0.495 |
| A | DoubletFinder | 205 | 0.30 | 0.52 | 0.384 |
| B | ours, auto | 234 | 0.20 | 0.39 | 0.268 |
| B | ours, estimate | 294 | 0.19 | 0.46 | 0.268 |
| B | scDblFinder | 266 | 0.31 | 0.68 | 0.428 |
| B | DoubletFinder | 234 | 0.20 | 0.39 | 0.269 |
| C | ours, auto | 336 | 0.46 | 0.51 | 0.483 |
| C | ours, estimate | 446 | 0.38 | 0.56 | 0.455 |
| C | scDblFinder | 468 | 0.45 | 0.69 | 0.545 |
| C | DoubletFinder | 334 | 0.46 | 0.50 | 0.481 |
| ctrl | ours, auto | 836 | 0.74 | 0.39 | 0.508 |
| ctrl | ours, estimate | 1927 | 0.57 | 0.68 | 0.619 |
| ctrl | scDblFinder | 1913 | 0.68 | 0.81 | 0.737 |
| ctrl | DoubletFinder | 843 | 0.33 | 0.18 | 0.230 |
| stim | ours, auto | 812 | 0.74 | 0.39 | 0.509 |
| stim | ours, estimate | 1913 | 0.54 | 0.66 | 0.591 |
| stim | scDblFinder | 1892 | 0.67 | 0.81 | 0.737 |
| stim | DoubletFinder | 814 | 0.28 | 0.15 | 0.195 |

scDblFinder calls about as many cells as it estimates doublets (6-14%) and reaches recall 0.68-0.81 at precision 0.31-0.68. Ours at `auto`
calls about 6% of cells whatever the lane (836 of 13853 on ctrl at 11.5% DBL), so recall stays at 0.39 there. DoubletFinder is held to nExp = 6%,
the same cap.

## `--threshold estimate` against `auto` (tuning_gain_check.py, 3 seeds per row)

F1:

```
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.4000    0.4004   +0.0004   0.0019  noise
kang_B                3    0.2675    0.2676   +0.0001   0.0037  noise
kang_C                3    0.4828    0.4548   -0.0281   0.0058  loss
kang_ctrl             3    0.5079    0.6191   +0.1112   0.0054  gain
kang_stim             3    0.5087    0.5910   +0.0823   0.0025  gain
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

Precision:

```
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.3190    0.3186   -0.0005   0.0016  noise
kang_B                3    0.2034    0.1895   -0.0139   0.0034  loss
kang_C                3    0.4608    0.3831   -0.0777   0.0085  loss
kang_ctrl             3    0.7374    0.5652   -0.1721   0.0062  loss
kang_stim             3    0.7443    0.5373   -0.2069   0.0100  loss
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

Recall:

```
dataset               n      base      cand      diff       sd  verdict
kang_A                3    0.5361    0.5389   +0.0028   0.0048  noise
kang_B                3    0.3907    0.4563   +0.0656   0.0206  gain
kang_C                3    0.5071    0.5596   +0.0525   0.0068  gain
kang_ctrl             3    0.3874    0.6843   +0.2969   0.0043  gain
kang_stim             3    0.3864    0.6569   +0.2705   0.0091  gain
PASS
```

`estimate` helps where the true rate is far above 6% (ctrl, stim: F1 +0.08 to +0.11, recall +0.27 to +0.30, precision -0.17 to -0.21). On lanes at
3-6% DBL it is noise (A, B) or a loss (C: F1 -0.028). F1 and precision FAIL, recall PASSes: `--threshold estimate` stays opt-in, no default
changes. This agrees with the HAEC result in `doublet_haec_lanes.md` on precision and differs on F1 (PASS there, FAIL here).

## Recall by cell type of the label (ours, `auto`)

| cell type of the label | A | B | C | ctrl | stim |
|---|---|---|---|---|---|
| CD4 T cells | 0.29 | 0.27 | 0.42 | 0.28 | 0.31 |
| CD14+ Monocytes | 0.62 | - | 0.53 | 0.40 | 0.40 |
| CD8 T cells | 0.77 | - | 0.61 | 0.56 | 0.46 |
| B cells | - | 0.44 | 0.54 | 0.38 | 0.34 |
| NK cells | - | - | 0.48 | 0.42 | 0.53 |
| FCGR3A+ Monocytes | - | - | 0.57 | 0.45 | 0.45 |
| Dendritic cells | - | - | - | 0.10 | - |
| Megakaryocytes | - | - | - | - | 0.05 |

Doublets labelled CD4 T (0.27-0.42) are the least often called of the large types; dendritic cell (0.10) and megakaryocyte (0.05) doublets are
rarely called (one sample each, 20 or more labelled doublets).
Cell types with fewer than 20 labelled doublets in a sample are left out.

## What scDblFinder does that ours does not

`doublet.rs` is Scrublet-style: random pairs of all observed cells (so also same-type pairs), neighbour fraction in the observed plus simulated
kNN, a Bayes score, and a histogram valley for the cut-off. scDblFinder at its defaults (`clusters = NULL`) also makes random artificial
doublets (an earlier version of this paragraph said between clusters only; that needs `clusters = TRUE`). It differs by training a boosted
classifier on neighbour and library-size features over `iter = 3` rounds and by setting the rate from the cell count. The ablation in
`doublet_kang_ablation.md` shows the classifier carries most of its AP gain, and `doublet_kang_xclust.md` and the `clusters = TRUE` variant show
that cross-cluster simulation does not improve ranking.

## Not verified

- Truth is demuxlet only (no same-donor doublets, ambs dropped, cell type taken from the authors' clustering). Genotype labels are not
  independent of the expression-based clusters used for the cell types.
- One dataset family (PBMC, 8 donors, 10x v1/v2). Whether the ranking holds on tissue with continuous states is untested.
- scDblFinder and DoubletFinder ran at defaults except nExp (DoubletFinder); no tuning, no `--clusters`/`dbr` settings, no `knownDoublets`.
  DoubletFinder pK was chosen without labels, which may explain its two weak lanes; the pK sweep was not compared with a labelled choice.
- scDblFinder ran with xgboost 2.1.4: the first environment (R 4.5, xgboost 3) printed a training failure and fell back to a previous iteration,
  so its results were discarded; the conda env with R 4.4 ran without the warning.
- Our tool was not changed; the AP gap of scDblFinder is a measurement, not a tested explanation.
- No confidence intervals beyond the seed sd (the data are fixed).
