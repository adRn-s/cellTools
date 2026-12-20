# Doublet detection against genotype labels

Default settings of `scDoublet-atac`, `scDoublet-rna`, `scDoublet-amulet` and `scDoublet-multiome` scored against demuxlet SNG/DBL calls
(see `data/README.md`). Labels are used only to score; no tool sees them. AUC and AP are over labelled SNG/DBL cells that were scored.
Parameter tuning of the matrix tools on the same stores is in `doublet_auto_params.md`; this file covers the default behaviour, the
call-rate trade-off and AMULET. "Default" means the defaults as of commit `ba69bb3` (`--n-pcs auto-ensemble`, `--n-neighbors auto`,
`--sim-ratio auto`, `--n-features auto`). The stores here use 5 kb tiles and a >= 3000-fragment cell list; `doublet_auto_params.md`
uses 500 bp tile stores and its own cell sets, so cell counts, AUC and AP differ between the two files and are not comparable one to one.

## Validation status and known gaps

| tool | validated on | result | missing |
|---|---|---|---|
| `scDoublet-atac` | ArchR cell-line mixes (hg19, 10x scATAC, genotype labels), HAEC lanes 1-7 (weak labels) | AUC 0.83-0.88 on ArchR; 0.53-0.66 on HAEC lanes 1-7 (`doublet_haec_lanes.md`) | one tissue with unambiguous labels |
| `scDoublet-rna` | HAEC lanes 1-7 RNA; Kang 2018 PBMC (5 lanes, demuxlet and cell types) | AUC 0.49-0.65 on HAEC (`doublet_haec_lanes.md`); 0.75-0.90 on Kang, AP 0.21-0.62, recall 0.39-0.54 at the 6% default (`doublet_kang_pbmc.md`); scDblFinder ranks better on all 5 lanes (AUC +0.002 to +0.06), DoubletFinder equal or worse | gap c closed with Kang (the 5 lanes are one PBMC dataset, no tissue with continuous states); the SHARE-seq mixes stay unusable (`doublet_rna_celltype_labels.md`); scDblFinder's AP gain comes mostly from its classifier, not from cross-cluster simulation (`doublet_kang_ablation.md`, `doublet_kang_xclust.md`); opt-in `--score classifier` (`doublet_kang_clf.md`) raises AP by 0.11 to 0.14 on Kang lanes A-C, helper PASS on AUC, AP, F1, default unchanged; HAEC lanes 1-7 (`doublet_haec_clf.md`): AP lower on 7 of 7, FAIL; SHARE-seq mixes (`doublet_shareseq_clf.md`): AUC below chance on GM12878+3T3 (17 positives), K562 truth ambiguous, brain valley rule called 42% of cells on one seed; Kang result does not generalise, default stays knn; classifier with `--threshold auto` now uses the expected-rate cut because the valley over-called on some seeds (`doublet_threshold_clf.md`); without the library-size feature (`--classifier-no-lib`, `doublet_classifier_nolib.md`) GM12878+3T3 AUC is 0.91 but Kang AP falls on 5 of 5 lanes, so the Kang gain is mostly depth; opt-in `--classifier-iter N` (scDblFinder-style refits, `doublet_classifier_iter.md`): helper FAIL on AUC, AP and F1 for N=1 and 2, so the one-pass training is not what limits it; **dropped**: `--score`, `--classifier-no-lib`, `--classifier-iter` and `gbm.rs` are removed, the `doublet_*clf*`, `doublet_classifier_*` and `doublet_threshold_clf` scripts need master at `4a511d6` to run |
| `scDoublet-amulet` | ArchR (5-7k fragments per cell, then >= 10000 and >= 20000), HAEC lanes 1-7 (all, >= 10000, >= 20000 fragments) | AUC 0.49-0.58 on all cells; at >= 20000 fragments 0.52-0.63 (best ArchR High 0.627, 638 cells); 0-20 calls per run (`doublet_amulet_depth.md`) | "works on deep data" is not supported by these two sets; untested on another chemistry or on hashtag truth |
| `scDoublet-multiome` | HAEC lanes 1-7 | AUC 0.50-0.66, between the two modalities on every lane (`doublet_haec_lanes.md`) | **no trustworthy ground truth** (demuxlet only; DBL fractions of 61% and 67% on lanes 2 and 1 unexplained); needs a multiome set with genotype or species-mix labels |
| `--threshold estimate` | ArchR (6 configurations), HAEC RNA and ATAC lanes 1-7, Kang 5 lanes | F1 0.60 against 0.30-0.37 at 6% on ArchR; HAEC lanes 1-7: F1 PASS, recall PASS, precision FAIL (`doublet_haec_lanes.md`); Kang: F1 FAIL (+0.08 to +0.11 on the 11.5% DBL lanes, -0.028 on lane C), precision FAIL, recall PASS (`doublet_kang_pbmc.md`) | unlabelled stores cannot be checked (skin 25%, brain10k RNA 16.6%) |

Limits that no further analysis here removes:
- Genotype labels miss same-donor and same-genotype doublets, so recall is a lower bound and precision is only a lower bound too where such doublets are among the "singlets".
- `--threshold estimate` under-calls on 25-34% mixes (homotypic and same-genotype doublets are not simulated-detectable) and over-calls on libraries without doublets, so it is opt-in.
- The 6% fallback rate is a convention, not an estimate.
- ArchR and HAEC are the only labelled ATAC sets; SHARE-seq species mixes were unreliable as truth.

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
brain10k (deeper, no labels) AMULET's 487 calls (auto/nb2, 4.82%) share 225 cells with the 349 matrix-ATAC calls (`--threshold 0.2`, the earlier defaults), 46% of AMULET's calls and 64% of the matrix calls, well above the roughly 17 cells expected by chance; so treat AMULET as an opt-in method that needs deep
libraries, and check the median overlap-loci count in `<stem>.doublet_overlaps.tsv` before trusting its calls.

## `--threshold estimate`: a label-free call rate (opt-in)

Without a valley, `--threshold auto` flags the top 6%. `--threshold estimate` flags the top `2 x` fraction of observed scores above
the median simulated-doublet score (never below `--expected-doublet-rate`; no estimate when it exceeds 35%, then the expected rate is used).
Labels only score it. It was chosen over a loading-table rate, a score-curve knee and a beta mixture fit (mean F1 over the six ArchR
store/cut-off combinations 0.65 against 0.41 / 0.56 / 0.59, 0.33 at 6% and 0.69 at the true rate).

| library | rule | called | precision | recall | F1 |
|---|---|---|---|---|---|
| Low (25.1% DBL) | 6% fallback | 467 | 0.991 | 0.225 | 0.37 |
| Low | `estimate` (13.4%) | 1,098 | 0.865 | 0.461 | 0.60 |
| High (33.9% DBL) | 6% fallback | 811 | 1.000 | 0.174 | 0.30 |
| High | `estimate` (17.8%) | 2,444 | 0.877 | 0.460 | 0.60 |

Why it is not the `auto` default:
- On the sparse SHARE-seq stores the observed scores sit above the simulated ones, so the raw estimate is 0.4-2.7 (3T3 hg19 2.7,
  brain 0.9, 3T3 mm10 1.5, lung 0.43); the 35% limit makes it fall back to 6% there (56, 78, 72 and 102 cells called). Without that limit it called 35%.
- SHARE skin (34k cells, no labels) gives 25%, brain10k ATAC 7.0%; neither can be checked. brain10k ATAC and GM3T3/K562 (valley found) are unaffected.
- On the toy stores of the test suite it over-calls: a unimodal store without doublets gets 32% and a planted-doublet store goes
  above its false-positive limit, so `auto` keeps the 6% contract.
- RNA tool (`scDoublet-rna --threshold estimate`, same code): HAEC lane 3 RNA (weak labels, 35% DBL): 6% fallback called 386, precision 0.865,
  recall 0.149, F1 0.25; `estimate` (13.4%) called 864, precision 0.678, recall 0.261, F1 0.38. On brain10k RNA (no labels) it gives
  16.6%, about twice the roughly 8% a 10k-cell 10x run is loaded for, while brain10k ATAC gives 7.0%: likely an over-call on a
  continuous tissue, another reason to keep it opt-in. A known or loading-table rate is the safer choice there.
- Sensitivity of the quantile (0.5) and the cap (0.35): over simulated-score quantiles 0.3-0.7 the estimate stays 0.12-0.32 on every
  labelled store (ArchR Low/High at 2000/3000/5000 cut-offs, HAEC RNA), while the sparse SHARE-seq stores give 0.40-1.3 (lung 0.40-0.48 is the
  closest). At q=0.5 the highest labelled estimate is 0.234 and lung 0.434, so a cap anywhere in 0.25-0.40 separates them; 0.35 is the middle
  of the window (0.25 would also reject skin, 0.40 fails at q=0.7, 0.50 never works). A lower quantile (0.3) raises F1 by 0.03-0.05 but
  narrows the gap, so 0.5 is kept. Every labelled store is still under-estimated (estimate 0.13-0.32 against a true 24-38%), within 0.02-0.08 F1 of calling at the true rate.
- It still under-calls on the cell-line mixes (true rate 25-34%) because same-genotype and homotypic doublets are not simulated-detectable.

## Trim sensitivity (`scDoublet-amulet --trim`)

`--trim` is the fraction of cells (lowest residuals kept) used for the dispersion fit. `--null auto` picked nb2 at every value. phi is the fitted nb2 dispersion; calls are the share of scored cells at q <= 0.01.

| trim | 3T3_hg19 phi | calls | 3T3_mm10 phi | calls | brain10k phi | calls |
|---|---|---|---|---|---|---|
| 0.5 | 0.505 | 0.00% | 2.014 | 0.19% | 0.438 | 1.21% |
| 0.7 | 0.337 | 0.00% | 0.899 | 0.19% | 0.221 | 3.74% |
| 0.8 | 0.318 | 0.00% | 0.212 | 0.24% | 0.168 | 4.61% |
| 0.9 (default) | 0.044 | 0.00% | 0.048 | 0.24% | 0.157 | 4.82% |
| 0.95 | 0.051 | 0.00% | 0.056 | 0.24% | 0.172 | 4.53% |
| 1.0 | 0.113 | 0.00% | 0.112 | 0.24% | 0.255 | 3.21% |

Calls are stable for trim 0.8-0.95. Below 0.7 the fit keeps too few cells, the dispersion inflates (3T3_mm10 phi 2.0 at 0.5) and calls collapse on brain10k (1.21% at 0.5, 3.74% at 0.7, against 4.82% at 0.9). At 1.0 the outlier doublets enter the fit and inflate phi (brain10k 0.157 to 0.255), which costs calls (3.21%). The default 0.9 is kept. The 3T3 files are flat because there is almost nothing to call.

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
