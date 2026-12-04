# data/

Inventory of the datasets available locally under `data/`. Everything here except this file is git-ignored (see `.gitignore`). The repo-root `README.md` documents the tools; this file only lists data.

Numbers marked "from the paper/GEO" were not recounted locally; the SHARE-seq barcode counts were.

## Overview

| Directory | Dataset | Organism / tissue | Platform | Modalities | Accession | Published |
|---|---|---|---|---|---|---|
| `brain10k/` | 10x GEM-X Multiome 10k human brain | Human, brain | 10x Genomics (droplet) | RNA + ATAC | none (10x public dataset) | no |
| `shareseq/` | SHARE-seq | Mouse skin, brain, lung; human and mouse cell lines | Plate-based split-pool indexing (not droplet) | RNA + ATAC | GEO GSE140203 | yes |
| `bmmc/` | NeurIPS 2021 BMMC multiome | Human, bone marrow mononuclear cells | 10x Genomics Multiome (droplet), multi-site and multi-donor | RNA + ATAC (processed) | GEO GSE194122 | yes (conference paper) |
| `dogma/` | DOGMA-seq PBMC | Human, PBMC | 10x Genomics-based (droplet), modified protocol | RNA + ATAC + protein (ADT) | GEO GSE166188 | yes |
| `auto_qc_runs/` | Outputs of `scDoublet` test runs | n/a | n/a | n/a | n/a | n/a |

## brain10k/

- Source: 10x Genomics public dataset `10k_Human_Brain_MO_gemx` (cell-arc 2.2.0), `https://cf.10xgenomics.com/samples/cell-arc/2.2.0/10k_Human_Brain_MO_gemx/`. Downloaded by `docs/tutorials/make_brain10k_data.py` (about 3.6 GB).
- Locally only `md5sums.txt` is present (checksums of the 19 files of the 10x release); the data files themselves are not in this checkout.
- Formats: `filtered_feature_bc_matrix.h5` (RNA), `atac_fragments.tsv.gz` + `.tbi` (tabix-indexed fragments), `atac_peaks.bed`, `per_barcode_metrics.csv`, BAMs, cloupe.
- Not published in a paper.

## shareseq/

- Paper: Ma S, et al. Chromatin potential identified by shared single-cell profiling of RNA and chromatin. Cell 2020. DOI 10.1016/j.cell.2020.09.056, PMID 33098772.
- GEO: GSE140203 (public Oct 2020; BioProject PRJNA588784, SRA SRP229493). Platforms GPL21626, GPL21697, GPL24247, GPL24676.
- Layout: `GSE140203_RAW.tar` (7.9 GB, as downloaded; size matches GEO) and `raw/` (its 52 extracted files, 5.1 GB). GEO's own file list is `filelist.txt`. The tar duplicates `raw/` and can be deleted.
- Technology: SHARE-seq, split-pool combinatorial barcoding in plates. Not droplet-based. Barcode = four rounds (R1, R2, R3, P1).
- Reference genomes: mouse samples mm10; human cell lines hg19; the species-mix samples are split into one hg19 and one mm10 file set.

### Samples (cells = lines in the ATAC `barcodes.txt.gz`)

| GSM | Name | Organism | ATAC cells | Notes |
|---|---|---|---|---|
| GSM4156590 / 601 | GM12878 rep1 | human | 1,932 | RNA counts file is empty (see Peculiarities) |
| GSM4156591 / 602 | GM12878 rep2 | human | 3,621 | |
| GSM4156592 / 603 | GM12878 rep3 | human | 67,418 | largest cell-line sample |
| GSM4156593 / 604, GSM4156594 / 605 | GM12878 + NIH-3T3 mix, hg19 and mm10 alignments | human + mouse | 2,737 (hg19), 3,035 (mm10) | species-mix |
| GSM4156595 / 606, GSM4156596 / 607 | K562 + Raw 264.7 mix, hg19 and mm10 alignments | human + mouse | 7,744 (hg19), 6,726 (mm10) | species-mix |
| GSM4156597 / 608 | skin, late anagen | mouse | 34,774 | fragments file 5.3 GB; `skin_celltype.txt.gz` labels |
| GSM4156599 / 610 | brain | mouse | 3,293 | `brain_celltype.txt.gz` labels |
| GSM4156600 / 611 | lung | mouse | 6,304 | |

The first GSM of each pair is the ATAC set, the second the RNA counts. In the file list, GSM4156598 and GSM4156609 do not exist as files.

### File formats (per sample, in `raw/`)

- `*.atac.fragments.bed.gz`: 4 columns, `chrom start end barcode`, barcode like `R1.77,R2.15,R3.31,P1.32` (comma-separated). No header, no count or strand column, not tabix-indexed. The first lines of the brain file list each fragment twice.
- `*.peaks.bed.gz`: 3-column BED of peaks (brain: 428,041 peaks).
- `*.counts.txt.gz`: ATAC peak x cell matrix in MatrixMarket coordinate format (brain: 428,041 x 3,293, 3,501,137 entries; rows follow `peaks.bed.gz`).
- `*.barcodes.txt.gz`: ATAC cell barcodes, dot-separated (`R1.01.R2.04.R3.55.P1.40`).
- `*.rna.counts.txt.gz`: dense gene x cell TSV with a header of cell barcodes (brain: 21,127 genes x 5,875 cells).
- `*_celltype.txt.gz` (skin, brain): columns `atac.bc`, `rna.bc`, `celltype`; maps ATAC barcodes to RNA barcodes.

## bmmc/

- Source: GEO GSE194122, NeurIPS 2021 Multimodal Single-Cell Data Integration competition (OpenProblems). Paper: Luecken MD, et al. A sandbox for prediction and integration of DNA, RNA, and proteins in single cells. NeurIPS 2021 Datasets and Benchmarks Track. No DOI.
- File: `GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad.gz` (2.7 GB gzipped AnnData). The CITE-seq counterpart (`..._cite_BMMC_processed.h5ad.gz`, 587 MB) is not downloaded.
- Technology: 10x Genomics Multiome, human bone marrow, several donors across several sequencing sites (the point of the dataset: batch and site variation). Donor, site and cell-type labels are in `obs`.
- Peculiarity: processed AnnData with RNA and ATAC peak counts, no fragments file. Fragments-based tools (e.g. AMULET, TSS enrichment) cannot run on it. Cell and donor counts: to be filled in after extraction.

## dogma/

- Paper: Mimitou EP, Lareau CA, et al. Scalable, multimodal profiling of chromatin accessibility, gene expression and protein levels in single cells. Nat Biotechnol 2021. DOI 10.1038/s41587-021-00927-2.
- GEO: GSE166188 (BioProject PRJNA699556, SRA SRP304750). `GSE156478` is the companion ASAP-seq / CITE-seq series, 19 GB, not downloaded.
- File: `GSE166188_RAW.tar` (6.27 GB) and `filelist.txt`. To be extracted into `raw/` and checked.
- Samples: human PBMC, two preparations, LLL and DIG (lysis protocols), each control (CTRL) and stimulated with anti-CD3/CD28 (STIM): GSM5065524 to GSM5065535. Per sample: `*_fragments.tsv.gz` (10x-style fragments), `*_per_barcode_metrics.csv.gz`, `*_GExp_ATAC_filtered_{barcodes,features,matrix}` (RNA + ATAC joint matrix, MatrixMarket), `*_ADT_allCounts.{barcodes,proteins,mtx}` (protein counts, 210-antibody panel).
- Peculiarity: the fragments files are `.tsv.gz` with no `.tbi` in the GEO tar; index them before tools that need random access.

## auto_qc_runs/

Output of `scDoublet` threshold and AMULET test runs (`scDoublet/`: `.doublets.zarr`, score and histogram TSVs, `run.log`). Produced by us, 2.6 GB, not a source dataset.

## Peculiarities

- Empty file: `shareseq/raw/GSM4156601_GM12878.rep1.rna.counts.txt.gz` is 0 bytes (`gzip -t` fails). GEO's own file list shows size 0, so it is empty at the source. GM12878 rep1 has ATAC but no RNA.
- Species mixes: the GM12878 + 3T3 and K562 + Raw 264.7 SHARE-seq samples contain human and mouse cells in the same wells, delivered as separate hg19 and mm10 files. Cross-species barcodes give ground-truth doublets.
- SHARE-seq brain is small: 3,293 ATAC cells (5,875 RNA cells), not 10k.
- SHARE-seq barcode formats differ between files: fragments use commas (`R1.77,R2.15,R3.31,P1.32`), barcodes and matrices use dots. The ATAC and RNA barcodes of the same cell differ in the last round (`P1.32` vs `P1.40` in the brain label file); use the `*_celltype.txt.gz` table (`atac.bc`, `rna.bc`) to match them.
- SHARE-seq fragments are not tabix-indexed and not 10x-formatted; check against `src/doublet_io.rs` before running.
- GSM numbers skip 598 and 609 in GSE140203.
- BMMC has no fragments (see above).
