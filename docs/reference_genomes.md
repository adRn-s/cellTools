# Reference genomes on the institute storage

Index of `/data/repository/organisms/`, the shared reference collection of the Bioinfo-Core team (read-only for users). The general layout is described in `/data/repository/organisms/README.txt`. Ask `bioinfo-core@ie-freiburg.mpg.de` for a missing genome or annotation. This file is a snapshot made on 2026-12-18 with a script over the directory listing; check the directory itself when a detail matters.

## Layout of one directory

- `genome_fasta/genome.fa`, `genome.fa.fai`, `genome.dict`, `genome.2bit`. `genome.chrom.sizes` is missing in some directories (`mm10_ucsc`, `mm39_ucsc`); the first two columns of `genome.fa.fai` are the same thing.
- One folder per annotation source (`gencode`, `ensembl`, ...) with one subfolder per release (`release-50`): `genes.gtf`, `genes.bed`, `genes.slop.gtf`, `transcript2gene.txt`. The newer UCSC and spike-in directories keep one annotation in `annotation/` itself (`genes.gtf`, `genes.bed`, `blacklist.bed`, `rmsk.txt`).
- `akundaje/blacklist.bed` (human) or `annotation/blacklist.bed` (the newer UCSC and spike-in directories): ENCODE blacklist regions.
- Aligner indices: `STARIndex`, `HISAT2Index`, `BowtieIndex`, `BWA*Index`, `SalmonIndex` and others, depending on the directory. Older directories keep them under `Indices/`.

## Chromosome names

The directory name tells the naming: `gencode` and `ucsc` use `chr1`, `chrM`; `ensembl` uses `1`, `MT`. Names inside a directory always match its fasta. Match them to the fragments, BAM or BED you combine with it (cellStudio checks this for the CELLxGENE examples).

## Directories

| Directory | First contig (count) | Annotation sources (latest release) | Blacklist | Indices |
|---|---|---|---|---|
| `.ASM127793v1_DrosophilaBusckii_ncbi_deprecated` | no fasta | - | - | - |
| `.ASM45736v1_ncbi_deprecated` | no fasta | - | - | - |
| `.ASM802v1_Wolbachia_ensembl_deprecated` | no fasta | - | - | - |
| `.AaegL3_ensembl_deprecated` | no fasta | - | - | - |
| `.AgamP4_ensembl_deprecated` | no fasta | - | - | - |
| `.DBusckii_Quinn_Assembly_deprecated` | no fasta | - | - | - |
| `.GRCh37_ensembl_deprecated` | no fasta | - | - | - |
| `.dicty_2.7_ensembl_deprecated` | no fasta | - | - | - |
| `.dm3_ensembl_deprecated` | no fasta | - | - | - |
| `.dm6_ensembl_deprecated` | no fasta | - | - | - |
| `.dm6_flybase_r6.12_deprecated` | no fasta | - | - | - |
| `.dvir1.3_ensembl_deprecated` | no fasta | - | - | - |
| `.snakemake` | no fasta | - | - | - |
| `AaegL5_ensembl_54` | `1` .. (2310) | ensembl (release-54) | - | Indices |
| `AaegL5_ensembl_63` | `1` .. (2310) | ensembl (release-63) | - | Indices |
| `Agambiae_ensembl_55` | `2L` .. (831) | ensembl (release-55) | - | Indices |
| `Agambiae_ensembl_63` | `2L` .. (831) | ensembl (release-63) | - | Indices |
| `CHM13_CAT_v2` | `chr1` .. (25) | NCBI | - | Indices |
| `Celegans_wormbase_PRJNA13758` | `I` .. (7) | wormbase | - | Indices |
| `Dmelanogaster_ensembl_106` | `2L` .. (1870) | ensembl (release-106) | - | Indices |
| `Dmelanogaster_ensembl_116` | `2L` .. (1870) | ensembl (release-116) | - | Indices |
| `GRCh38_blueprint` | `chr1` .. (195) | blueprint (20150407) | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `GRCh38_dm6_spikein_gencode50` | `chr1` .. (2576) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `GRCh38_ensembl` | `1` .. (194) | gencode (release_31), ensembl (release-91), Ensembl (release-91), UCSC | `akundaje/blacklist.bed` | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `GRCh38_gencode_40` | `chr1` .. (639) | gencode (release-40) | `akundaje/blacklist.bed` | Indices |
| `GRCh38_gencode_50` | `chr1` .. (706) | gencode (release-50) | `akundaje/blacklist.bed` | Indices |
| `GRCh38_mm10_spikein_gencode50` | `chr1` .. (772) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `GRCh38_sacCer_spikein_gencode50` | `chr1` .. (723) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `GRCm37_ensembl` | `NT_166325` .. (211) | gencode, ensembl (release-65), Ensembl (release-65), UCSC | `ENCODE` | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `GRCm38_dm6_ensembl` | `1` .. (1936) | annotation | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `GRCm38_dm6_spikein_ensembl102` | `1` .. (1936) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `GRCm38_ensembl` | `1` .. (66) | gencode, ensembl (release-91), Ensembl (release-91), UCSC, DKFZ | `akundaje/blacklist.bed` | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `GRCm38_ensembl_release_102` | `1` .. (66) | ensembl (release-116), DKFZ | - | Indices |
| `GRCm38_hg38_spikein_ensembl102` | `1` .. (772) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `GRCm38_lambda_spikein_ensembl102` | `1` .. (67) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `GRCm39_dm6_spikein_ensembl116` | `1` .. (1931) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `GRCm39_ensembl_106` | `1` .. (61) | ensembl (release-106) | - | Indices |
| `GRCm39_ensembl_release_116` | `1` .. (61) | ensembl (release-116) | - | Indices |
| `GRCm39_ncbi` | no fasta | NCBI (190082020) | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `GRCz10_ensembl` | `1` .. (1061) | ensembl (release-91), Ensembl (release-91), UCSC | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `GRCz11_ensembl` | no fasta | ensembl (release-100), UCSC | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `Ggallus_ensembl_110` | `1` .. (214) | ensembl (release-110) | - | Indices |
| `LinAna1.0_ensembl` | `LFEI01000001` .. (3830) | Ensembl (release-35) | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `Rprolixus_ensembl_55` | `KQ034056` .. (16537) | ensembl (release-55) | - | Indices |
| `S.pombe_ASM294v2_dm6_spikein_ensembl63` | `I` .. (1876) | annotation | - | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `S.pombe_v3_dm6_spikein_ncbi` | `NC_003424.3` .. (1874) | annotation | - | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `SacCer_R64_ensembl` | `I` .. (17) | ensembl (release-116) | - | Indices |
| `SchizoSPombe_ASM294v2_ensembl` | `I` .. (6) | Ensembl (release-35) | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `SchizoSPombe_NCBI_v3` | `NC_003424.3` .. (4) | NCBI (release-v3) | - | Indices |
| `SchizoSPombe_ensembl63_v2` | `I` .. (6) | ensembl (release-63) | - | Indices |
| `Spur_4.2_ensembl` | `Scaffold5` .. (32008) | Ensembl (release-35) | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `T2T-CHM13v2.0_ensembl` | `1` .. (24) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `T2T-mouse_ensembl` | `1` .. (238) | ensembl (2024-08) | - | Indices |
| `TAIR10_ensembl_57` | `1` .. (7) | ensembl (release-57) | - | Indices |
| `TAIR10_ensembl_63` | `1` .. (7) | ensembl (release-63) | - | Indices |
| `Triticum_aestivum_60` | `1A` .. (22) | ensembl (release-60) | - | Indices |
| `Triticum_aestivum_63` | no fasta | ensembl (release-63) | - | Indices |
| `WBcel235_ensembl` | `I` .. (7) | Ensembl (release-91) | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `Zv9_ensembl` | `1` .. (1133) | ensembl (release-78), Ensembl (release-78), UCSC | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `dm6_lambda_spikein_ensembl116` | `2L` .. (1871) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `dm6_ucsc` | `chr2L` .. (1870) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `hg38_dm6_spikein_ucsc` | `chr1` .. (2325) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `hg38_ucsc` | `chr1` .. (455) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `hs37d5_ensembl` | `1` .. (86) | gencode (release_19), UCSC | `ENCODE` | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `logs` | no fasta | - | - | - |
| `mm10_dm6_spikein_ucsc` | `chr1` .. (1936) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `mm10_ucsc` | `chr1` .. (66) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `mm39_dm6_spikein_ucsc` | `chr1` .. (1931) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `mm39_ucsc` | `chr1` .. (61) | annotation (rmsk.txt) | `annotation/blacklist.bed` | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `oyster_v9_ensembl` | `scaffold22` .. (7658) | Ensembl (release-35) | - | BWA, BWA2, BWA2meth, BWAmeth, Bismark, Bowtie, HISAT, HISAT2, Novoalign, NovoalignMethyl, STAR |
| `sacCer3_ucsc` | `chrI` .. (17) | annotation | - | BWA, BWA-MEM2, BWAmeth, BWAmeth2, Bowtie, HISAT2, STAR, Salmon |
| `triticum_aestivum_ensembl-bk` | `1A` .. (22) | ensembl (release-60) | - | - |

## Used by the repo

- `cellTools.ui.server.examples` takes the chromosome sizes and the blacklist for the CELLxGENE multiome examples from `GRCh38_gencode_50`, `mm10_ucsc` and `mm39_ucsc`.
