# Doublet detection: what the defaults are based on

This note explains the defaults of `cellDoublet-rna`, `cellDoublet-atac`, `cellDoublet-amulet` and `cellDoublet-multiome` and when to change them. Flags and outputs are in [doublet_tools](../doublet_tools.md). Labels only score the output; no tool sees them.

## Datasets

- **ArchR cell lines** (10x scATAC, hg19, low and high loading): demuxlet labels, 20-38% doublets.
- **HAEC multiome**, lanes 1-7 (6 pooled donors): demuxlet labels, RNA and ATAC. The labels look unreliable (lanes 1 and 2 are 67% and 61% doublets).
- **Kang 2018 PBMC** (10x RNA, 8 donors, 5 lanes): demuxlet labels and cell types, 3.3-11.5% doublets.
- **Unlabelled**: brain10k (10x multiome) and the SHARE-seq stores (species mixes, brain, lung, skin). They show what the rules choose, not accuracy.

Metrics: AUC and average precision (AP) of the doublet score against the labels. AP of a random ranking equals the doublet fraction.

## Auto rules

The four autos (`--n-pcs`, `--n-neighbors`, `--sim-ratio`, `--n-features`) are the defaults of both matrix tools. On three labelled ATAC stores they raised AP from 0.387 / 0.703 / 0.686 to 0.418 / 0.816 / 0.795 at about twice the runtime. `--n-pcs 30 --n-features 50000 --sim-ratio 2 --n-neighbors <k0>` gives fixed Scrublet-like settings.

### Threshold

`--threshold auto` cuts at the valley between the two modes of the simulated scores. Most real data have no valley (all SHARE-seq stores except K562, brain10k RNA and ATAC), so it falls back to the top `--expected-doublet-rate` fraction and says so on stderr.

### Expected doublet rate

The default 0.06 is a convention, not an estimate. It under-calls when the real rate is higher:

| data | doublets | called at 6% | precision | recall |
|---|---|---|---|---|
| ArchR cell lines | 25-34% | 6% | 0.99-1.00 | 0.15-0.25 |
| Kang control lane | 11.5% | 836 of 13853 | 0.74 | 0.39 |

If you know the loading rate, pass `--threshold expected --expected-doublet-rate R`. At the true rate the ArchR stores reach precision 0.68 and recall 0.68.

### Estimated rate

`--threshold estimate` (opt-in) flags twice the fraction of observed scores above the median simulated score, never below the expected rate, and falls back to 6% above 35%. F1 on ArchR: 0.60 against 0.30-0.37 at 6%. On HAEC it raised F1 and recall but lowered precision. On Kang it raised F1 by 0.08 to 0.11 on the two 11.5% lanes, lost 0.028 on lane C and lowered precision on every lane. On brain10k RNA (no labels) it called 16.6%, likely an over-call. Use it when the rate is unknown and probably high; it is not the default.

### Neighbours

`--n-neighbors auto` picks k from 0.18 to 4 x k0 (k0 = round(0.5 sqrt(n_cells))) by leave-one-out log-loss. AP at the log-loss choice against k0: ArchR high 0.805 vs 0.773, ArchR low 0.777 vs 0.749, HAEC lane 3 0.401 vs 0.399. AIC chose the same k; BIC over-smoothed.

### Principal components

`--n-pcs auto-ensemble` scores the scree choice k, 2k and 4k (ATAC capped at 20 components) and averages the scores. No single PC count is best everywhere (5 on HAEC lane 6, 20-30 on lane 7). Mean AP:

| tool | stores | 30 PCs | scree choice alone | auto-ensemble |
|---|---|---|---|---|
| `cellDoublet-atac` | 9 (ArchR, HAEC 1-7) | 0.545 | 0.574 | 0.587 |
| `cellDoublet-rna` | 7 (HAEC 1-7) | 0.5627 | 0.5617 | 0.5665 |

The ATAC ensemble had the best or tied-best AP on 7 of 9 stores. On four faint-signal HAEC lanes its AUC is lower than at 30 PCs; `--n-pcs 30` restores that. The RNA gain is small.

### Simulation ratio

`--sim-ratio auto` raises the ratio until the split-half reliability of the scores reaches 0.95, between 1 and 4. AP gains little above 2 (ratio 1 to 2: +0.003 to +0.004). It picked 1 on the ArchR stores and brain10k, 2.5 on HAEC lane 3, and 4 on sparse SHARE-seq stores.

### ATAC features

`--n-features auto` keeps the features detected in at least 0.5% of the scored cells (10k to 1M). On 500 bp tiles AP rises up to 200-400k features; 50000 lost 0.02-0.03 AP, and the auto choice was within 0.009 of the best count. It costs time (+60 s on HAEC lane 3 at 508k features). On 5 kb tiles `auto,max=100000` is within 0.008 AP of 50000.

### AMULET minimum fragments

`cellDoublet-amulet --min-fragments` stays 500. `auto` changed 0-5 calls per dataset with no labelled gain. `--trim` 0.8-0.95 gives the same calls; below 0.7 calls collapse.

## Per tool

### cellDoublet-rna

Kang PBMC: AUC 0.75-0.90, AP 0.21-0.62, recall 0.39-0.54 at the 6% default. scDblFinder ranked better on all 5 lanes (AUC +0.002 to +0.06, AP +0.08 to +0.23). DoubletFinder was equal on the small lanes and worse on the two large ones. Doublets labelled CD4 T cell were called least often (recall 0.27-0.42). HAEC lanes: AUC 0.49-0.65.

### cellDoublet-atac

ArchR cell lines: AUC 0.83-0.88 on 5 kb tiles. HAEC lanes: AUC 0.53-0.66.

### cellDoublet-amulet

Needs deep libraries, and even then ranked weakly. AUC 0.57-0.58 on ArchR (5-7k fragments per cell) and 0.49-0.57 on HAEC; on cells with 20000+ fragments 0.52-0.63. It called 0-20 cells per run. Before you trust its calls, check that the median overlap-loci count in its per-cell overlap table is above 0.

### cellDoublet-multiome

The combined modes are not validated against trustworthy labels. On HAEC lanes 1-7 `--mode any` reached AUC 0.50-0.66, between the two modalities, and never beat the better one.

## Validation status and caveats

- Demuxlet labels miss same-donor doublets (about 1 in 8 on Kang, about 17% on HAEC), so recall is a lower bound. ArchR labels have no homotypic doublets.
- ArchR and HAEC are the only labelled ATAC sets. The HAEC labels look unreliable, so HAEC numbers rank settings weakly.
- Kang is one PBMC dataset. No tissue with continuous states has doublet labels here.
- The SHARE-seq species mixes have too few cross-species doublets to serve as truth.
- Numbers from 500 bp and 5 kb tile stores use different cell sets; compare settings within one table, not across tables.
