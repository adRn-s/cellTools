# Doublet detection against genotype labels

Default settings of `scDoublet-atac`, `scDoublet-rna`, `scDoublet-amulet` and `scDoublet-multiome` scored against demuxlet SNG/DBL calls
(see `data/README.md`). Labels are used only to score; no tool sees them. AUC and AP are over labelled SNG/DBL cells that were scored.
Parameter tuning of the matrix tools on the same stores is in `doublet_auto_params.md`; this file covers the default behaviour, the
call-rate trade-off and AMULET.

## Setup

- GSE162690 (ArchR cell-line mix, hg19, 10x scATAC). No cell list exists, so cells = barcodes with >= 3000 fragments (Low 8,197,
  High 13,753; 2,000 and 5,000 also tried). 5 kb tile matrices from `scCountMatrix`, hs37d5 ENCODE blacklist with a `chr` prefix.
- GSE228428 lane 3 (HAEC multiome, hg38, 6 pooled donors): the 6,582 cells of the filtered barcodes file, `scRNA` store and 5 kb
  tiles, GRCh38 ENCODE blacklist.
- Same-genotype doublets look like singlets, so recall is a lower bound (cell-line mix: none by design; HAEC: about 17% of doublets).

## ArchR cell lines (matrix ATAC, default `--threshold auto`)

`--threshold auto` finds no valley on either library and falls back to the expected rate (6%), as designed.

| library | cut-off | cells | DBL | AUC | AP | called | precision | recall |
|---|---|---|---|---|---|---|---|---|
| Low | 2000 | 10,138 | 23.5% | 0.873 | 0.766 | 603 | 0.990 | 0.251 |
| Low | 3000 | 8,197 | 25.1% | 0.871 | 0.780 | 467 | 0.991 | 0.225 |
| Low | 5000 | 5,216 | 29.5% | 0.884 | 0.824 | 303 | 0.990 | 0.195 |
| High | 2000 | 16,633 | 31.6% | 0.831 | 0.756 | 961 | 1.000 | 0.183 |
| High | 3000 | 13,747 | 33.9% | 0.848 | 0.785 | 811 | 1.000 | 0.174 |
| High | 5000 | 9,282 | 37.9% | 0.862 | 0.823 | 528 | 0.996 | 0.150 |

The ranking is insensitive to the cut-off (AUC 0.83-0.88). A stricter cut-off removes shallow cells, so the task gets slightly easier.

Call rate: with `--threshold expected --expected-doublet-rate` set to the label rate (0.25 / 0.34, which uses the labels, so an upper bound)
the 3000 cut gives Low 2,040 calls, precision 0.68, recall 0.675; High 4,655 calls, precision 0.68, recall 0.677. At the default 6%
precision is about 0.99 and recall 0.15-0.25. The top few percent of scores are almost all true doublets and the ranking decays after
that (precision at k = number of labelled doublets: 0.68). If the real doublet rate is high (overloaded libraries) raise
`--expected-doublet-rate`; the simulated-score histogram has no valley to find it from.

## AMULET (`scDoublet-amulet`, `--null auto`, blacklist)

| dataset | cells | AUC | AP | called | precision | recall |
|---|---|---|---|---|---|---|
| ArchR Low | 8,197 | 0.573 | 0.300 | 12 | 0.25 | 0.001 |
| ArchR High | 13,747 | 0.576 | 0.384 | 20 | 0.15 | 0.001 |
| HAEC lane 3 | 6,416 | 0.526 | 0.376 | 4 | 0.25 | 0.000 |

Near chance. Median overlap loci per cell is 0 for singlets and doublets at 5-7k fragments per cell; depth alone gives AUC 0.60-0.63 on
ArchR. Likely causes (not tested): 10x scATAC v1 depth is too low for coverage-3 loci, and cancer cell lines are aneuploid. On
brain10k (deeper, no labels) AMULET calls overlap the matrix-ATAC calls strongly, so treat AMULET as an opt-in method that needs deep
libraries, and check the median overlap-loci count in `<stem>.doublet_overlaps.tsv` before trusting its calls.

## HAEC lane 3 (inconclusive)

| method | cells | AUC | AP | called | precision | recall |
|---|---|---|---|---|---|---|
| RNA | 6,428 | 0.553 | 0.508 | 371 | 0.85 | 0.14 |
| ATAC matrix | 6,253 | 0.559 | 0.437 | 317 | 0.63 | 0.09 |
| multiome `any` | 6,569 | 0.554 | 0.485 | 568 | 0.72 | 0.18 |

The labels look unreliable here: 35% doublets, and ATAC fragment depth gives AUC 0.49 (doublets are not deeper than singlets; RNA UMI depth
0.54). Pooled HAECs are also one cell type across donors, so a doublet is expression-homotypic. The calls that are made are mostly labelled
doublets (RNA precision 0.85), but the lane cannot rank the methods.

## Other datasets

SHARE-seq GM12878 + 3T3 (species mix, no same-species labels) and the SHARE-seq mouse samples have no usable doublet truth; see `data/README.md`.
