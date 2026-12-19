# cellDoublet-rna `--score classifier` vs `knn` on SHARE-seq RNA

Script: `doublet_shareseq_clf.py`. Data: `TSV doublet_shareseq_clf.tsv`. Follows `doublet_kang_clf.md`.

## Setup

- Input: GSE140203 RNA counts, read in place from `data/shareseq/raw`. Dense gene x barcode tables, converted to 10x-style MTX (genes x cells) under the scratch dir.
- Barcodes normalised from commas to dots (`R1.01.R2.01.R3.06.P1.55`), the form of the `*_celltype.txt.gz` label files.
- Species mixes: one combined matrix per mix. Human genes from the hg19 file as `hg_<gene>`, mouse genes from the mm10 file as `mm_<gene>`. Barcodes = union of both files, zeros where absent.
- Pipeline per sample: `cellQC-rna-rs` (defaults), `cellRNA-rs` (defaults), then `cellDoublet-rna-rs --threshold auto --score knn|classifier`, seeds 0 1 2, `-p 4`.
- Truth (species mixes only): barcode with >= 200 UMI total is doublet (1) if human UMI fraction is in [0.2, 0.8], singlet (0) otherwise. Barcodes below 200 UMI are unlabelled. Sensitivity count with [0.2, 0.6] is reported in the tables.
- No truth for skin and brain. Only called counts, knn vs classifier agreement, and called fractions per provided cell type.
- No subsampling. Skin is run in full. Each skin doublet run takes about 5 min at `-p 4`.

## Per-sample tables

### Species mixes (labelled)

| sample | barcodes (union) | >= 200 UMI | labelled and scored after QC | positives (band 0.2-0.8) | positives (band 0.2-0.6) |
|---|---|---|---|---|---|
| GM12878_3T3 | 4,091 | 3,768 | 3,747 | 17 | 9 (pre-QC) |
| K562_Raw264.7 | 13,238 | 10,739 | 9,903 | 613 | 17 (pre-QC) |

Positives are counted among labelled barcodes that pass the cellQC gate. Pre-QC counts are from the whole >= 200 UMI set.

| sample | setting | AUC (3 seeds) | AP (3 seeds) | called (of scored) |
|---|---|---|---|---|
| GM12878_3T3 | knn | 0.864 (0.869, 0.880, 0.843) | 0.129 (0.119, 0.147, 0.122) | 225 (6.0%) |
| GM12878_3T3 | classifier | 0.326 (0.289, 0.332, 0.357) | 0.121 (0.121, 0.122, 0.121) | 225 (6.0%) |
| K562_Raw264.7 | knn | 0.475 (0.471, 0.463, 0.490) | 0.064 (0.063, 0.063, 0.066) | 593 (6.0%) |
| K562_Raw264.7 | classifier | 0.518 (0.521, 0.511, 0.522) | 0.075 (0.076, 0.073, 0.076) | 67 (0.7%) |

knn vs classifier agreement (all cells scored): Spearman of scores, top-N overlap with N = knn called count.

| sample | Spearman (3 seeds) | top-N overlap (3 seeds) |
|---|---|---|
| GM12878_3T3 | 0.342 (0.353, 0.340, 0.332) | 0.056 (0.049, 0.071, 0.049) |
| K562_Raw264.7 | 0.743 (0.738, 0.736, 0.754) | 0.385 (0.389, 0.363, 0.402) |

K562 label distribution (human UMI fraction, >= 200 UMI, pre-QC): 0.0-0.1: 5,560; 0.1-0.6: 104; 0.6-0.7: 44; 0.7-0.8: 545; 0.8-0.9: 679; 0.9-1.0: 3,807. Most "doublets" sit in the 0.7-0.8 edge of the smeared peak. They are not a clean mixed band.

### Unlabelled samples

| sample | cells | setting | called (3 seeds) | called fraction |
|---|---|---|---|---|
| brain (mouse) | 3,998 scored (5,875 RNA barcodes; 3,293 with a cell-type label pre-QC) | knn | 240, 238, 239 | 6.0% |
| brain (mouse) | | classifier | 240, 240, 1,681 | 6.0%, 6.0%, 42.1% |
| skin, late anagen (mouse) | 40,780 scored (42,948 RNA barcodes; 34,774 with a cell-type label pre-QC) | knn | 2,446, 2,443, 2,445 | 6.0% |
| skin, late anagen (mouse) | | classifier | 2,447, 2,447, 2,447 | 6.0% |

knn vs classifier agreement: brain Spearman 0.933 (0.932, 0.928, 0.938), top-N overlap 0.354 (0.321, 0.345, 0.398). Skin Spearman 0.877 (0.878, 0.876, 0.878), top-N overlap 0.566 (0.560, 0.564, 0.573).

Brain seed 2, classifier: `--threshold auto` took the valley rule at 0.2556 (`auto: valley`) and called 1,681 of 3,998 cells. Seeds 0 and 1 fell back to the expected-rate rule and called 240. Brain knn seeds all used the fallback.

#### Called fraction per cell type, mean over seeds (seed values in brackets)

Brain (knn | classifier):

| cell type | n | knn | classifier |
|---|---|---|---|
| A1.E1 | 129 | 0.119 | 0.222 (0.070, 0.085, 0.512) |
| EN01 | 327 | 0.012 | 0.104 (0.012, 0.018, 0.281) |
| EN06 | 132 | 0.045 | 0.306 (0.091, 0.091, 0.735) |
| IN02 | 182 | 0.059 | 0.249 (0.082, 0.066, 0.599) |
| MX | 185 | 0.449 | 0.535 (0.341, 0.389, 0.876) |
| P1 | 151 | 0.214 | 0.415 (0.199, 0.166, 0.881) |

Brain: MX and P1 are the most-called types under knn. The remaining 14 types are in the table of the script output (`called_frac:<type>` rows in the TSV).

Skin (knn | classifier):

| cell type | n | knn | classifier |
|---|---|---|---|
| Basal | 7,787 | 0.028 | 0.044 |
| Dermal Papilla | 766 | 0.132 | 0.111 |
| Endothelial | 927 | 0.109 | 0.104 |
| Medulla | 981 | 0.099 | 0.106 |
| ORS | 1,029 | 0.107 | 0.087 |
| Infundibulum | 4,139 | 0.048 | 0.049 |
| Spinous | 3,146 | 0.046 | 0.051 |
| Mix | 2,543 | 0.067 | 0.059 |
| alowCD34+ bulge | 1,877 | 0.090 | 0.074 |

Skin: the other 13 types are in the TSV (`called_frac:<type>`). Called fractions match within about 0.02 for almost all types.

## Helper output

`python docs/benchmarks/tuning_gain_check.py doublet_shareseq_clf.tsv --baseline knn --candidate classifier --where metric=auc`

```
dataset               n      base      cand      diff       sd  verdict
GM12878_3T3           3    0.8638    0.3260   -0.5379   0.0343  loss
K562_Raw264.7         3    0.4749    0.5177   +0.0428   0.0138  gain
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

`... --where metric=ap`

```
dataset               n      base      cand      diff       sd  verdict
GM12878_3T3           3    0.1294    0.1213   -0.0081   0.0156  noise
K562_Raw264.7         3    0.0640    0.0748   +0.0108   0.0020  gain
FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)
```

The helper needs 2 gains and no loss for PASS. Result: FAIL on both metrics. The K562 "gain" sits on a near-chance AUC (0.47 and 0.52) against an ambiguous label. GM12878 has only 17 positives, so its verdict is weak, but the classifier AUC of 0.33 is below chance on every seed.

## Finding

The classifier does not hold up on these data. Do not flip the default on this evidence.

- GM12878+3T3 (cross-species mixes, the easiest doublet case): knn AUC 0.86, classifier AUC 0.33. The classifier ranks the 17 mixed barcodes below singlets. Helper verdict: loss on AUC, noise on AP.
- K562+Raw264.7: both settings are near chance (knn 0.47, classifier 0.52). The label is dominated by the smeared 0.7-0.9 peak, so no setting can be scored reliably. Helper verdict: gain on both metrics, but this reflects label noise, not doublet detection. The classifier calls 67 cells against 593 for knn.
- Brain: seed 2 classifier failure. Auto valley rule at 0.2556 called 42% of cells, called fractions rise in nearly every brain type (for example EN06 0.735, IN02 0.599, MX 0.876, P1 0.881 at seed 2). Seeds 0 and 1 gave 240 calls, in line with knn. This is a threshold-rule instability, not a scoring result. Not fixed here (no Rust changes in scope).
- Skin: both settings call the same number of cells (about 2,446) and agree moderately (Spearman 0.88, top-N overlap 0.57). Per-type called fractions are close except for a few types. No truth, so this is agreement only, not accuracy.

Conclusion: on SHARE-seq RNA the classifier is worse or no better than knn. The one dataset with a usable mixed-species label shows the classifier below chance. Keep `--score knn` as the default.

## Why the classifier is below chance on GM12878+3T3

Diagnosis, seed 0 (knn AUC 0.869, classifier 0.289, 17 labelled positives): the positives are low-depth barcodes. Median UMI is 343 for the 17
positives against 1510 for the 3730 negatives, and the AUC of log UMI against the label is 0.139. The classifier has a log library-size feature
(a simulated doublet has the summed depth of its parents), so it scores shallow cells as observed and deep cells as doublets, which inverts the
ranking on a label that marks shallow cells. This is a property of the label (mixed-species fraction at 200 to 400 UMI is noisy), not a wiring error
in the feature code; it does show the classifier ranks partly by depth. The knn AUC on this label may also reflect depth, which was not tested.
Not tested: the classifier without the library-size feature.

## Not verified

- Truth is species-mixture fraction only. A cross-species doublet is an easy case: the two genomes separate the cells. Same-species or same-donor doublets are not tested here.
- Labels for GM12878+3T3 are based on 17 positives after QC (19 before). Thin, so the AUC and AP estimates are rough.
- K562+Raw264.7: the smeared peak (0.7-0.9) overlaps the 0.2-0.8 band. Most positives sit at the 0.7-0.8 edge. The truth is ambiguous and the AUC and AP are not reliable. The 0.2-0.6 band gives only 17 positives (pre-QC), a different and small set.
- Skin and brain: no truth. No AUC or AP reported. Called fractions per cell type are descriptive only, not accuracy.
- Skin and brain labels: the cell-type table is matched pre-QC through `rna.bc`. Cells dropped by the QC gate are not in the per-type rows.
- No subsampling used. Skin (42,948 RNA barcodes) ran in full. Each doublet run about 5 min at `-p 4`.
- One seed set (0, 1, 2) on one run of cellQC and cellRNA. Seed variation in the doublet step is shown; variation in QC is not.
- Brain seed-2 valley outlier is reported, not diagnosed beyond the threshold log line.
- The HAEC lanes and the other benchmark sets are not part of this run.
