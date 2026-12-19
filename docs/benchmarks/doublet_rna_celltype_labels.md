# `scDoublet-rna`: is there a local set with cell-type labels and doublet truth?

Outcome: no. Gap c of `doublet_validation.md` (does `scDoublet-rna` hold up when the cells differ by type, not only by donor) could not be
closed with the data that was local on 2026-12-18. Nothing was run through `scDoublet-rna` for this question and no label was constructed.
It was closed afterwards with the Kang 2018 PBMC set that the last section names: see `doublet_kang_pbmc.md`.

Checked, by `data/README.md` and by reading the files:

| dataset | cell-type labels | doublet truth | verdict |
|---|---|---|---|
| `haec_multiome` lanes 1-7 | no (donor only) | demuxlet DBL, heterotypic donors only | donor labels, not types |
| `archr_celllines` | cell lines (ATAC) | demuxlet DBL | ATAC only, no RNA |
| `bmmc` | 22 types | none | no doublet truth |
| `martzloff` | mouse scRNA project (R/Seurat code and reports) | none | no doublet truth |
| `doublet_validation/` | none | none | holds our own outputs |
| `shareseq` GM12878 + 3T3, K562 + Raw 264.7 (RNA, GSE140203) | two species = two cell types | cross-species barcodes | see below |

## SHARE-seq species mixes

The RNA counts exist as separate hg19 and mm10 files (GSM4156604-607). `doublet_species_mix_truth.py` sums the UMIs per barcode in each file
(barcodes with >= 200 UMI over both) and writes the histogram of the human UMI fraction to `doublet_species_mix_truth.tsv`:

| human UMI fraction | GM12878 + 3T3 | K562 + Raw 264.7 |
|---|---|---|
| < 0.1 | 2267 | 5560 |
| 0.1-0.2 | 59 | 87 |
| 0.2-0.6 | 9 | 17 |
| 0.6-0.7 | 7 | 44 |
| 0.7-0.8 | 3 | 545 |
| 0.8-0.9 | 89 | 679 |
| >= 0.9 | 1334 | 3807 |
| barcodes with >= 200 UMI | 3768 | 10739 |

GM12878 + 3T3 has two clean peaks and about 0.5% of barcodes (19 of 3768) at 0.2-0.8, too few to score a ranking. For K562 + Raw 264.7 the
human peak spreads over 0.7-0.9 (cause not investigated; cross-mapped reads are one candidate), so no band marks the doublets. Species mixes carry only cross-species
doublets (heterotypic by construction, and the ATAC runs in `doublet_validation.md` already treat them as unreliable truth).

## What would close it

A scRNA set with both annotated cell types and genotype or hashtag doublet calls: the demuxlet PBMC set (Kang 2018, GSE96583: 8 donors, cell-type
annotation, demuxlet doublets) or a cell-hashing PBMC set with annotation. Add it to `data/README.md` and rerun the HAEC RNA protocol of
`doublet_haec_lanes.py` on it.

## Not verified

- The 0.2-0.8 cut and the 200-UMI floor are chosen by eye from the histogram. The table rows 0.2-0.6 sum the four 0.1-wide bins of the TSV.
- Nothing says that mixed-fraction barcodes are doublets (ambient RNA gives the same signature).
- `bmmc` and `martzloff` were read from `data/README.md` and the file lists, not opened.
