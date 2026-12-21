# data/

Inventory of the datasets available locally under `data/`. Everything here except this file is git-ignored (see `.gitignore`). The repo-root `README.md` documents the tools; this file only lists data.

The data physically lives in the master checkout (`/scratch/local/nano/home/bioinfo/scdeeptools/data/`). Worktrees reach it through symlinks (`data/<name>` -> master's `data/<name>`).

Cell counts below were counted locally from the downloaded files, except where marked "from the paper/GEO".

## Overview

| Directory | Dataset | Organism / tissue | Platform | Modalities | Accession | Doublet labels | Published |
|---|---|---|---|---|---|---|---|
| `brain10k/` | 10x GEM-X Multiome 10k human brain | Human, brain | 10x Genomics (droplet) | RNA + ATAC | none (10x public dataset) | no | no |
| `shareseq/` | SHARE-seq | Mouse skin, brain, lung; human and mouse cell lines | Plate-based split-pool indexing (not droplet) | RNA + ATAC | GEO GSE140203 | only via human/mouse species mixes | yes |
| `bmmc/` | NeurIPS 2021 BMMC multiome | Human, bone marrow mononuclear cells | 10x Genomics Multiome, 4 sites, 10 donors | RNA + ATAC (processed) | GEO GSE194122 | no | yes (conference paper) |
| `dogma/` | DOGMA-seq PBMC | Human, PBMC | 10x Genomics-based, modified protocol | RNA + ATAC + protein (ADT) | GEO GSE166188 | no | yes |
| `archr_celllines/` | ArchR cell-line mix | Human, 10 cell lines mixed | 10x scATAC | ATAC | GEO GSE162690 | yes, demuxlet (genotype); #40 candidate (ATAC) | yes |
| `haec_multiome/` | HAEC multiome, all 7 lanes | Human, aortic endothelial cells, 6 pooled donors | 10x Multiome | RNA + ATAC | GEO GSE228428 | yes, demuxlet (genotype); #40 candidate (multiome) | yes |
| `kang2018_pbmc/` | Kang 2018 PBMC, 8 donors per batch (16 in all), control and IFN-beta (batch 1: lanes A-C, batch 2: ctrl, stim) | Human, PBMC | 10x Chromium v1/v2 | RNA only | GEO GSE96583 | yes, demuxlet (genotype) and cell types; used by `doublet_kang_pbmc.md` | yes (Nat Biotechnol 2018) |
| `hgmm_atac10k/` | 10k 1:1 GM12878 + EL4, ATAC v2 | Human + mouse cell lines (nuclei) | 10x scATAC v2, Chromium X | ATAC | none (10x public dataset) | yes, species-mix; #40 candidate (deep ATAC) | no |
| `pbmc_atac10k/` | 10k human PBMC, ATAC v2 | Human, PBMC (nuclei) | 10x scATAC v2, Chromium X | ATAC only | none (10x public dataset) | no | no |
| `pbmc_rna10k/` | 10k human PBMC, 3' v3 | Human, PBMC (cells) | 10x 3' v3 | RNA only | none (10x public dataset) | no | no |
| `tabula_muris_ss2/` | Tabula Muris, FACS / Smart-seq2, 18 tissues | Mouse | Smart-seq2 | RNA only | GEO GSE109774 | no | yes (Nature 2018) |
| `lung_snrna/` | Human lung snRNA (3 age groups) | Human, lung | snRNA-seq | RNA only (pairs with `lung_snatac/`) | GEO GSE161382 | no | yes |
| `lung_snatac/` | Human lung snATAC (3 age groups) | Human, lung | snATAC-seq | ATAC only, per-donor matrices (no fragments) | GEO GSE161381 | no | yes |
| `pbmc_granulocyte_sorted_3k/` | 10x Multiome PBMC 3k, granulocytes removed by sorting | Human, PBMC (nuclei) | 10x Multiome | RNA + ATAC | none (10x public dataset) | no | no |
| `pbmc3k_raw.h5ad`, `pbmc3k_chr21.tar.gz` | Small PBMC 3k test inputs (files, not folders) | Human, PBMC | 10x | RNA (`.h5ad`); ATAC chr21 slice (tar) | none | no | no |
| `martzloff/` | Internal core-facility project (EU056361 and related samples), not public | Mouse | 10x (Cell Ranger outs) | RNA | none (internal) | no | no |

Folders that hold our own outputs, not source data, are listed under [Not source datasets](#not-source-datasets).

## Checksums

Every dataset has an `md5sums.txt` (check with `cd data/<name> && md5sum -c md5sums.txt`). GEO and 10x publish no checksums for these files, so every list was computed by us from the files on disk, and it can only show that a file changed after that date, not that the download was complete.

- Computed right after download: `brain10k/` (from the 10x release), `hgmm_atac10k/`, `pbmc_atac10k/`, `pbmc_rna10k/`, `tabula_muris_ss2/`, `lung_snrna/`, `lung_snatac/`.
- Computed later, on 2026-12-21, for data downloaded before checksums were required (card #10): `archr_celllines/`, `bmmc/`, `dogma/`, `haec_multiome/`, `kang2018_pbmc/`, `shareseq/`, `pbmc_granulocyte_sorted_3k/`. These cover the downloaded files only: `dogma/` and `shareseq/` the GEO tar, `filelist.txt` and `raw/` (not our `bl/`, `frag/`, `zarr/`, `out/`); `pbmc_granulocyte_sorted_3k/` the `pbmc_granulocyte_sorted_3k_*` files from 10x. `dl.log` files are left out. The `.tbi` files built locally (`archr_celllines/`, unpacked in `haec_multiome/`) are included.
- Also computed on 2026-12-21: `reference/` (all files), `martzloff/` (all files; internal data, so these show only that a file changed after that date), and `data/md5sums.txt` for the two loose files `pbmc3k_raw.h5ad` and `pbmc3k_chr21.tar.gz`.
- The working folders under [Not source datasets](#not-source-datasets) have no checksums.

## Reference genomes

Genomes, annotations (GTF, BED), chromosome sizes, blacklists and aligner indices are not stored here. Use the shared collection `/data/repository/organisms/` (read-only, one directory per genome and annotation release). The index is [docs/reference_genomes.md](../docs/reference_genomes.md): layout of a directory, chromosome naming (`chr1` against `1`), and which directory has which genome, annotation and blacklist.

One exception, kept for older notes and scripts: `reference/` has `gencode.v32.annotation.gtf.gz` and `gencode.v44.annotation.gtf.gz` (GENCODE, GRCh38) and `GRCh38.chrom.sizes` (194 contigs), downloaded for the brain10k benchmark (`brain10k_work/NOTES.md`, 2026-11-03). Do not add to it; new work reads from `/data/repository/organisms/`.

## brain10k/

- Source: 10x Genomics public dataset `10k_Human_Brain_MO_gemx` (cell-arc 2.2.0), `https://cf.10xgenomics.com/samples/cell-arc/2.2.0/10k_Human_Brain_MO_gemx/`. Downloaded by `docs/tutorials/make_brain10k_data.py` (about 3.6 GB without the BAMs). The folder is 77 GB on disk because it also holds the two BAMs of the release (ATAC 44 GB, GEX 25 GB), the cut-site bigWig (2.4 GB), the cloupe (1.2 GB) and our `extracted/` (0.7 GB).
- `md5sums.txt` lists the 19 files of the 10x release (checksums).
- Formats: `filtered_feature_bc_matrix.h5` (RNA), `atac_fragments.tsv.gz` + `.tbi` (tabix-indexed fragments), `atac_peaks.bed`, `per_barcode_metrics.csv`, BAMs, cloupe.
- Not published in a paper.
- Cells or nuclei: **nuclei (SN)**. The 10x dataset page lists "Cells or Nuclei: Nuclei" (snap-frozen brain from Avaden BioSciences, nuclei isolated with protocol CG000375 Rev D, GEM-X Epi Multiome, about 80k ATAC and 50k GEX read pairs per cell, CC BY 4.0, published 2026-04-20). Expect lower RNA quality than whole cells. Page: `https://www.10xgenomics.com/datasets/multiome-gemx-10k-human-brain`.

## shareseq/

- Paper: Ma S, et al. Chromatin potential identified by shared single-cell profiling of RNA and chromatin. Cell 2020. DOI 10.1016/j.cell.2020.09.056, PMID 33098772.
- GEO: GSE140203 (public Oct 2020; BioProject PRJNA588784, SRA SRP229493). Platforms GPL21626, GPL21697, GPL24247, GPL24676.
- Layout:
  - `GSE140203_RAW.tar` (7.9 GB as downloaded; size matches GEO) and `raw/` (its 52 extracted files, 5.1 GB). The tar duplicates `raw/` and can be deleted. GEO's file list is `filelist.txt`.
  - `bl/` (`hg19.bed`, `mm10.bed`: blacklists), `frag/` (`hg19.bed.gz`, `mm10.bed.gz`: fragments prepared from `raw/`), `zarr/` (per-sample count-matrix stores: `brain`, `lung`, `skin`, `K562`, `GM3T3`, `3T3_hg19`, `3T3_mm10`) and `out/` (`cellDoublet` results). These four folders were made by our ATAC doublet test runs, not downloaded.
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

- `*.atac.fragments.bed.gz`: 4 columns, `chrom start end barcode`, barcode like `R1.77,R2.15,R3.31,P1.32` (comma-separated). No header, no count or strand column, not tabix-indexed. Every fragment is listed twice, not adjacent (brain chr1: 1,914,766 lines, 957,337 unique): deduplicate (`sort -u`) before counting fragments or calling peaks.
- `*.peaks.bed.gz`: 3-column BED of peaks (brain: 428,041 peaks).
- `*.counts.txt.gz`: ATAC peak x cell matrix in MatrixMarket coordinate format (brain: 428,041 x 3,293, 3,501,137 entries; rows follow `peaks.bed.gz`).
- `*.barcodes.txt.gz`: ATAC cell barcodes, dot-separated (`R1.01.R2.04.R3.55.P1.40`).
- `*.rna.counts.txt.gz`: dense gene x cell TSV with a header of cell barcodes (brain: 21,127 genes x 5,875 cells).
- `*_celltype.txt.gz` (skin, brain): columns `atac.bc`, `rna.bc`, `celltype`; maps ATAC barcodes to RNA barcodes.

## bmmc/

- Source: GEO GSE194122, NeurIPS 2021 Multimodal Single-Cell Data Integration competition (OpenProblems). Paper: Luecken MD, et al. A sandbox for prediction and integration of DNA, RNA, and proteins in single cells. NeurIPS 2021 Datasets and Benchmarks Track. No DOI.
- Files: `GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad` (3.1 GB, decompressed) and the original `.h5ad.gz` (2.9 GB; can be deleted). The CITE-seq counterpart (`..._cite_BMMC_processed.h5ad.gz`, 587 MB) is not downloaded.
- Content: 69,249 cells x 129,921 features (13,431 gene expression + 116,490 ATAC peaks), human, GRCh38 (`uns/genome`).
- `X` is normalised; raw counts are in `layers['counts']`. `obsm` has `ATAC_lsi_full`, `ATAC_lsi_red`, `ATAC_gene_activity`, `ATAC_umap`, `GEX_X_pca`, `GEX_X_umap`.
- `obs`: `cell_type` (22 types), `batch` (13), `Site` (4: site1 17,243 / site2 15,226 / site3 14,556 / site4 22,224 cells), `DonorID` (10 donors), plus donor age, sex, BMI, blood type and per-modality QC columns (`ATAC_atac_fragments`, `ATAC_blacklist_fraction`, `GEX_n_counts`, ...).
- Technology: 10x Genomics Multiome, 10 healthy donors over 4 sequencing sites (the point of the dataset: batch and site variation).
- Peculiarity: processed AnnData, no fragments file. Fragments-based tools (AMULET, TSS enrichment) cannot run on it, only the peak matrix.

## dogma/

- Paper: Mimitou EP, Lareau CA, et al. Scalable, multimodal profiling of chromatin accessibility, gene expression and protein levels in single cells. Nat Biotechnol 2021. DOI 10.1038/s41587-021-00927-2.
- GEO: GSE166188 (BioProject PRJNA699556, SRA SRP304750). `GSE156478` is the companion ASAP-seq / CITE-seq series (19 GB), not downloaded.
- Layout: `GSE166188_RAW.tar` (6.27 GB; size matches GEO; can be deleted) and `raw/` (its 32 files, extracted, all pass `gzip -t`). `filelist.txt` is GEO's file list.
- Samples: human PBMC, two preparations, LLL and DIG (lysis protocols), each control (CTRL) and stimulated with anti-CD3/CD28 (STIM): GSM5065524 to GSM5065535.

| Sample | Joint RNA+ATAC cells |
|---|---|
| LLL CTRL | 8,591 |
| LLL STIM | 7,264 |
| DIG CTRL | 11,868 |
| DIG STIM | 11,651 |

- Per sample: `*_fragments.tsv.gz` (10x-style, `chr`-prefixed), `*_per_barcode_metrics.csv.gz`, `*_GExp_ATAC_filtered_{barcodes,features,matrix}` (RNA + ATAC joint matrix, MatrixMarket, cellranger-arc 1.0.0; 36,601 genes + 84,846 peaks), `*_ADT_allCounts.{barcodes,proteins,mtx}` (protein counts, 210-antibody panel).
- Genome: GRCh38 (gene coordinates, e.g. MIR1302-2HG at chr1:29,553).
- Peculiarities: the fragments files have no `.tbi` in the GEO tar (index them before tools that need random access). The ADT barcode lists (683k to 732k barcodes) include non-cell barcodes; restrict them to the filtered cells.

## archr_celllines/

- Paper: Granja JM, et al. ArchR: an integrative and scalable software package for single-cell chromatin accessibility analysis. Nat Genet 2021, PMID 33633365.
- GEO: GSE162690 (BioProject PRJNA682619, SRA SRP295963). Only samples GSM4957261 (high loading) and GSM4957262 (low loading) are kept; the `.rds` matrices and bulk ATAC samples are not downloaded.
- Technology: 10x scATAC (cellranger-atac 1.0.0), ten human cell lines mixed in one library: K562, Jurkat, THP1, GM12878, MCF7, MCF10A, HeLa, HT1080, T24, 293T. Genome hg19 (GEO processing notes), `chr`-prefixed contigs, 24 per library.
- Files (in `archr_celllines/`):
  - `GSE162690_CellLine_HighLoading.fragments.tsv.gz` (1.5 GB) and `GSE162690_CellLine_LowLoading.fragments.tsv.gz` (0.8 GB), bgzip; the `.tbi` indexes were built locally with pysam (GEO provides none).
  - `GSE162690_demuxlet_CellLineHigh_mergedBAMs.best.txt.gz` and `..._CellLineLow_...best.txt.gz`: demuxlet output (22 columns; `BEST` starts with `SNG`, `DBL` or `AMB`).
- Doublet labels: genotype (demuxlet against bulk-ATAC cell-line genotypes). The high-loading library is deliberately doublet-rich. No homotypic doublets by design (a doublet of two cells of the same line looks like a singlet), so recall against these labels is a lower bound.
- The label files list every barcode, not only cells (High 75,964 rows, Low 54,871, mostly `AMB`). There is no cell list: choose a minimum fragment count. Calls among barcodes by fragment count:

| Library | >=1000 fragments | >=3000 | >=5000 |
|---|---|---|---|
| Low | 12,857 (2,701 DBL) | 8,197 (2,060 DBL) | 5,216 (1,539 DBL) |
| High | 20,846 (6,016 DBL) | 13,753 (4,657 DBL) | 9,282 (3,517 DBL) |

  A stricter cut-off raises the doublet fraction, since doublets have more fragments.
- Barcodes carry `-1` suffixes in both the fragments and the label files.

## haec_multiome/

- GEO: GSE228428 (BioProject PRJNA949674; PMIDs 37066416, 38578680). Human aortic endothelial cells (HAECs), treated with and without EndMT-promoting perturbations, six genotyped donors pooled per lane, 7 lanes in the tar. Platform: 10x Multiome. Genome: hg38 per the donor VCF (not checked against the fragments).
- All seven lanes are kept (`haec_multiome/lane3/` to `lane7/`): fetched from the 11.7 GB `GSE228428_RAW.tar` with HTTP range requests, not the whole tar (lanes 1, 2, 4-7 = GSM7120589-602, `snt`, `sil1b`, `CR74-75_2` to `CR74-75_5`: demuxlet `.best.gz`, RNA barcodes and `.h5` (no `matrix.mtx.gz`, no features file), ATAC fragments with the unpacked `.tbi`; filtered barcodes carrying demuxlet DBL: 2,175 (lane 1), 3,468 (lane 2), 1,293 (lane 4), 1,427 (lane 5), 1,765 (lane 6), 1,720 (lane 7)). The donor VCFs are not downloaded.
- Files (in `lane3/`):
  - ATAC: `GSM7120594_CR74-75_1_atac_fragments.tsv.gz` (0.8 GB) and `.tbi` (the GEO `.tbi.gz` is double-compressed; `.tbi` is the unpacked index, the `.tbi.gz` can be ignored).
  - RNA: `GSM7120593_lane3_filtered_feature_bc_matrix.h5`, `_barcodes.tsv.gz` (6,582 cells), `_features.tsv.gz`. The redundant `matrix.mtx.gz` was skipped.
  - Labels: `GSM7120593_CR74-75_1.demuxlet.concat.best.gz` (91,025 barcodes; same 22-column demuxlet format as above).
- Doublet labels among the 6,582 filtered cells: 4,271 singlets (`SNG`), 2,310 doublets (`DBL`), 1 ambiguous (`AMB`), i.e. 35% doublets.
- Caveats: 35% is far above what a multiome lane normally gives, so either the lane was heavily overloaded or demuxlet over-calls doublets here; not verified. With 6 donors about 17% of true doublets are same-donor, so they are unlabelled and look like singlets; any method that finds them scores false positives.

## kang2018_pbmc/

- Paper: Kang HM, et al. Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. Nat Biotechnol 2018. GEO GSE96583.
- Files (148 MB): `GSE96583_RAW.tar` (76 MB) and `raw/` (its 10 files, extracted, all pass `gzip -t`; the tar duplicates `raw/` and can be deleted), `GSE96583_batch{1,2}.genes.tsv.gz` (Ensembl ID and symbol), `GSE96583_batch{1,2}.total.tsne.df.tsv.gz` (labels, see below), `GSE96583_genes.txt.gz` (a one-column gene list exported from R, not needed).
- Samples and formats:

| GSM | Sample | Cells (barcodes) | Matrix |
|---|---|---|---|
| GSM2560245 | batch 1, lane A | 3,639 | `A.mat.gz`, MatrixMarket integer, 32,738 genes (`batch1.genes.tsv.gz`) |
| GSM2560246 | batch 1, lane B | 4,246 | `B.mat.gz`, same format |
| GSM2560247 | batch 1, lane C | 6,145 | `C.mat.gz`, same format |
| GSM2560248 | batch 2, control | 14,619 | `2.1.mtx.gz`, MatrixMarket real, 35,635 genes (`batch2.genes.tsv.gz`) |
| GSM2560249 | batch 2, IFN-beta | 14,446 | `2.2.mtx.gz`, same format |

  Barcodes carry a `-1` suffix. The matrix extension `.mat.gz` (batch 1) is MatrixMarket, the same as `.mtx.gz`.
- Labels in `*.total.tsne.df.tsv.gz`, one row per barcode of the matrices: demuxlet call (`multiplets`: `singlet`, `doublet`, `ambs`), donor (`ind`), cell type, cluster and the authors' tSNE. Batch 1 columns `tsne1 tsne2 batch cluster multiplets cell.type ind`; batch 2 `tsne1 tsne2 ind stim cluster cell multiplets` (different order and names).
  - Batch 1: A 3,178 singlets / 120 doublets / 341 ambs; B 3,666 / 128 / 452; C 4,975 / 308 / 862. 94 rows have `ind` = `NA`.
  - Batch 2: control 12,315 / 1,598 / 706; IFN-beta 12,364 / 1,571 / 511.
- Donors: batch 1 1043, 1079, 1085, 1154, 1249, 1493, 1511, 1598; batch 2 101, 107, 1015, 1016, 1039, 1244, 1256, 1488. The two batches share no donor.
- Caveat: demuxlet cannot see same-donor doublets (about 1 in 8 with 8 donors), so the doublet labels give a lower bound on recall. Benchmark: [docs/benchmarks/doublet_kang_pbmc.md](../docs/benchmarks/doublet_kang_pbmc.md).

## pbmc_granulocyte_sorted_3k/

- Source: 10x Genomics public dataset "PBMC from a healthy donor, granulocytes removed through cell sorting (3k)", Cell Ranger ARC 2.0.0, GRCh38, `https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_3k/`. Not published in a paper.
- 2,711 cells (`is_cell` = 1 in `per_barcode_metrics.csv`).
- Downloaded (prefix `pbmc_granulocyte_sorted_3k_`, 8.3 GB): `filtered_feature_bc_matrix.h5` (39 MB), `atac_fragments.tsv.gz` (468 MB) + `.tbi`, `atac_peaks.bed`, `per_barcode_metrics.csv` (78 MB), `analysis.tar.gz` (207 MB), `atac_possorted_bam.bam` (7.5 GB) + `.bai`.
- Made by us (about 14 GB, mostly the two `split_bam*` folders at 6.1 GB each; the folder is 22 GB with the downloads): `chr21_cells.fragments.tsv.gz` + `.tbi` (chr21 fragments of the cells), `clusters_1000.tsv`, `clusters_graphclust.tsv`, `peaks_5pct.bed`, `peaks.mat.gz`, `peaks_heatmap.png`, `bw/` (one bigWig per graph cluster), `analysis/` (the unpacked tar), `split_1000/`, `split_bam/`, `split_bam_timed/`, `split_frag/` and their `.log` files.
- Used by the tests (`tests/test_cellcountmatrix_*.py`, `test_cellfragcoverage_gate.py`, `test_cellmudata_gate.py`). Do not move or rename these files.
- `docs/tutorials/make_tutorial_data.py` builds the tutorial's chr21 slice from the same 10x release over HTTP; it does not read this folder.

## pbmc3k_raw.h5ad and pbmc3k_chr21.tar.gz

- `pbmc3k_raw.h5ad` (5.9 MB): 2,698 PBMC cells after QC, raw counts, no labels. Input of the `pbmc3k` set in `docs/benchmarks/umap_rs_eval_prep.py`. Origin not recorded; the cell count matches the scanpy "pbmc3k" tutorial set after its QC (not checked further).
- `pbmc3k_chr21.tar.gz` (5.5 MB): the output of `docs/tutorials/make_tutorial_data.py` (chr21 fragments, peaks, GENCODE v32 chr21 genes, `chrom.sizes`, `clusters.tsv`, `cell_calls.tsv`) from `pbmc_granulocyte_sorted_3k`, packed for upload (`brain10k_work/NOTES.md`). The CI notebooks build the same files themselves.

## martzloff/

- Internal core-facility project, mouse, 10x Cell Ranger outputs (`resources/raw_data/counts_EU056361/...`, SCF-GFP digest), R/Quarto analysis code (`code/`, `Makefile`) and the reports sent to the user (`reports/`). 70 GB, almost all in `resources/`.
- Not public: do not share it or copy it out of this machine. No md5, not a download.
- Used as a real RNA dataset by the cellStudio tests and docs (`tests/test_cellstudio_server.py`, `test_cellstudio_umap.py`, `test_workflow.py`, `test_cellmarkers_cli.py`, `docs/cellstudio/`); the tests skip when the file is missing.

## Not source datasets

Our own outputs, kept here for the benchmarks and notes that read them. No md5, not part of the inventory.

- `auto_qc_runs/`: output of `cellDoublet` threshold and AMULET test runs (folder `scDoublet/`, named after the tool's old name: `.doublets.zarr`, score and histogram TSVs, `run.log`). 2.5 GB.
- `brain10k_work/`: chr1 slice of brain10k and the QC benchmark against SnapATAC2 (`NOTES.md`, scripts, results). 3.6 GB. Read by `docs/benchmarks/bench.py`, `like_for_like.py`, `per_cell_qc_regen.py`, `spectral_n_features.py`.
- `doublet_validation/`: doublet-tool runs on `archr_celllines` (`archr/`), `haec_multiome` (`haec/`) and the rate studies (`rate_est/`, `rate_study/`). 6.2 GB. Read by `docs/benchmarks/doublet_gaps_common.py`, `spectral_n_features.py`.
- `like_for_like/`: RNA, ATAC and WNN Zarr stores of the like-for-like comparison. 258 MB. Read by `docs/benchmarks/like_for_like.py`, `umap_rs_eval_prep.py`.
- `rendered`: symlink to `~/syncthing/public/cellTools` (rendered notebooks and reports for sharing).

## Peculiarities

- Empty file: `shareseq/raw/GSM4156601_GM12878.rep1.rna.counts.txt.gz` is 0 bytes (`gzip -t` fails). GEO's own file list shows size 0, so it is empty at the source. GM12878 rep1 has ATAC but no RNA.
- Species mixes: the GM12878 + 3T3 and K562 + Raw 264.7 SHARE-seq samples contain human and mouse cells in the same wells, delivered as separate hg19 and mm10 files. Cross-species barcodes give ground-truth doublets.
- SHARE-seq brain is small: 3,293 ATAC cells (5,875 RNA cells), not 10k.
- SHARE-seq barcode formats differ between files: fragments use commas (`R1.77,R2.15,R3.31,P1.32`), barcodes and matrices use dots. The ATAC and RNA barcodes of the same cell differ in the last round (`P1.32` vs `P1.40` in the brain label file); use the `*_celltype.txt.gz` table (`atac.bc`, `rna.bc`) to match them.
- SHARE-seq fragments are not tabix-indexed and not 10x-formatted; check against `src/doublet_io.rs` before running.
- GSM numbers skip 598 and 609 in GSE140203.
- BMMC has no fragments (see above).
- Genotype (demuxlet) labels cover every barcode in the library, mostly empty or low-coverage `AMB`; restrict to cells before computing doublet rates.
- GEO delivers some indexes unusably: GSE162690 has no `.tbi`, DOGMA has none, GSE228428's are `.tbi.gz` (double-compressed).

## hgmm_atac10k/

- Source: 10x Genomics public dataset "10k 1:1 Mixture of Human GM12878 and Mouse EL4 Cells, ATAC v2, Chromium X" (Cell Ranger ATAC 2.1.0, published 2022-03-29, CC BY 4.0), `https://cf.10xgenomics.com/samples/cell-atac/2.1.0/10k_hgmm_ATACv2_nextgem_Chromium_X/`. Nuclei, about 100k read pairs per cell. Not published in a paper. Downloaded 2026-12-18.
- Files (about 3.5 GB; `md5sums.txt` is ours, computed after download): `fragments.tsv.gz` (3.24 GB, `gzip -t` ok) + `.tbi`, `singlecell.csv`, `peaks.bed`, `filtered_peak_bc_matrix.h5` (174 MB), `summary.json`, `web_summary.html`.
- Labels: `singlecell.csv` has `is_GRCh38_cell_barcode` and `is_mm10_cell_barcode`. 10x annotates 5,064 human and 5,545 mouse nuclei. Counted locally: 4,595 barcodes flagged human only, 5,076 mouse only, 469 flagged as both (species-mix doublets; the flags are per-genome cell calls, so the counts differ from 10x's annotated numbers). Candidate for #40 (deep ATAC doublet labels).
- Genomes: GRCh38 + mm10 combined reference.

## pbmc_atac10k/

- Source: 10x Genomics public dataset "10k Human PBMCs, ATAC v2, Chromium X" (Cell Ranger ATAC 2.1.0, CC BY 4.0), `https://cf.10xgenomics.com/samples/cell-atac/2.1.0/10k_pbmc_ATACv2_nextgem_Chromium_X/`. Healthy male donor, nuclei. Not published in a paper. Downloaded 2026-12-18.
- Files (about 2.5 GB, same file set as `hgmm_atac10k/`): `fragments.tsv.gz` (2.34 GB, `gzip -t` ok) + `.tbi`, `singlecell.csv`, `peaks.bed`, `filtered_peak_bc_matrix.h5` (157 MB), `summary.json`, `web_summary.html`. `md5sums.txt` computed after download.
- Purpose: ATAC-only gap, and the ATAC half of a pairing test against `pbmc_rna10k/`. Both are PBMC, but different donors, preparations and chemistries, so they are NOT paired cells: use them only for tests that need an unpaired RNA and ATAC set.
- No doublet labels.

## pbmc_rna10k/

- Source: 10x Genomics public dataset `pbmc_10k_v3` (Single Cell 3' v3, Cell Ranger 3.0.0), `https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/`. Whole cells (not nuclei). Downloaded 2026-12-18.
- Files (about 46 MB): `filtered_feature_bc_matrix.h5` (37 MB), `metrics_summary.csv`, `web_summary.html`; `md5sums.txt` computed after download.
- 11,769 estimated cells, median 1,906 genes and 6,521 UMIs per cell (`metrics_summary.csv`). No doublet labels. RNA-only gap.

## tabula_muris_ss2/

- Source: GEO GSE109774 (Tabula Muris Consortium, Nature 2018, PMID 30283141), mouse. Downloaded 2026-12-18, 3.6 GB.
- Files: the 18 per-tissue `GSE109774_<Tissue>.tar.gz` (Bladder, Brain_Microglia, Brain_Neurons, Colon, Fat, Heart, Kidney, Liver, Lung, Mammary, Marrow, Muscle, Pancreas, Skin, Spleen, Thymus, Tongue, Trachea) plus `GSE109774_list_of_SRR_accessions_and_raw_filenames.txt.gz`. `GSE109774_RAW.tar` (10x samples) is NOT downloaded. All `.gz` pass `gzip -t`; `md5sums.txt` computed after download.
- Layout: one CSV per cell inside each tarball (`<Tissue>/<well>-<plate>.csv`, gene,count rows; about 23.4k genes per file). Cell counts per tissue (CSV members): Bladder 1638, Brain_Microglia 4762, Brain_Neurons 5799, Colon 4149, Fat 5862, Heart 7115, Kidney 865, Liver 981, Lung 1923, Mammary 2663, Marrow 5355, Muscle 2102, Pancreas 1961, Skin 2464, Spleen 1718, Thymus 1580, Tongue 1432, Trachea 1391. Cell-type labels are not in these files.
- Not on CELLxGENE in this form (Tabula Muris Senis is, but is not the original; not used).

## lung_snrna/ and lung_snatac/

- Source: GEO SuperSeries GSE161383 (PMID 33164753), human lung, 3 age groups. `lung_snrna/` = GSE161382, `lung_snatac/` = GSE161381. Downloaded 2026-12-18 (473 MB and 1.6 GB). Raw reads are controlled access (dbGaP phs001961).
- `lung_snrna/`: `counts.mtx.gz` (216 MB), `data.mtx.gz` (254 MB), `features`, `barcodes`, `metadata.txt.gz` (Seurat columns incl. `donor`, `age`, `sex`, `batch`, `celltype`, `lineage`), `UMAP_coord`. Donors in metadata: D032 D046 D062 D088 D122 D139 D150 D175 D231.
- `lung_snatac/`: `GSE161381_RAW.tar` (33 files, per-sample `.mtx.gz` + `.barcodes.tsv.gz` + `.regions.tsv.gz`: peak-by-cell matrices, NO fragments), cluster labels with UMAP, `filelist.txt`. Samples D032, D046, D062, D088, D110, D122, D139, D150, D175, D231 (D032 also has a `-2` library, GSM6509438). D110 has ATAC but no RNA in the metadata, so it is a natural "ATAC only" sample. snATAC barcodes carry the donor prefix (`D062_<barcode>`).
- Use: pairing test with one modality missing, from same-donor RNA and ATAC (not multiome, cells are not barcode-matched). Matrices only, so fragment-based tools cannot run on it.
- `GSE161381_RAW.tar` stays packed (not extracted).

## Gaps from card #10 still open

- Granja 2019, GEO GSE139369 (`RAW.tar` 20 GB): not downloaded. The lung pair covers the same-donor RNA + ATAC need; fetch it only if a test needs fragments.
- A real library where one modality failed: nothing found. D110 in `lung_snatac/` is the closest natural case (ATAC present, RNA absent).
- Multiome with doublet labels: `haec_multiome/` (demuxlet). No other found.
