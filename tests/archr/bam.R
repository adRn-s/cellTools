# Usage: Rscript bam.R <cells.bam> <gtf> <contig> <length> <outdir>
# createArrowFiles from a BAM (barcode in the CB tag, ArchR default offsets +4/-5, proper-pair forward reads),
# TileMatrix 500 bp, raw and binarized -> tiles_raw.mtx / tiles_bin.mtx (tiles x cells) + cells.txt.
suppressMessages({library(ArchR); library(rtracklayer); library(GenomicRanges); library(Matrix)})
a <- commandArgs(TRUE); BAM <- a[1]; GTF <- a[2]; CH <- a[3]; LEN <- as.integer(a[4]); OUT <- a[5]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); setwd(OUT); addArchRThreads(threads = 2)
gtf <- import(GTF, format = "gtf"); gtf <- gtf[seqnames(gtf) == CH]; seqlevels(gtf) <- CH
g <- gtf[gtf$type == "gene"]; mcols(g) <- DataFrame(symbol = g$gene_name, gene_id = g$gene_id)
ex <- gtf[gtf$type == "exon"]; mcols(ex) <- DataFrame(symbol = ex$gene_name, gene_id = ex$gene_id)
tss <- resize(g, 1, fix = "start"); mcols(tss) <- DataFrame(tx_name = g$gene_id, symbol = g$symbol)
geneAnnotation <- createGeneAnnotation(genes = g, exons = ex, TSS = tss)
cs <- GRanges(CH, IRanges(1, LEN)); seqlengths(cs) <- LEN
genomeAnnotation <- SimpleList(genome = "BSgenome.Hsapiens.UCSC.hg38", chromSizes = cs, blacklist = GRanges())
af <- createArrowFiles(inputFiles = BAM, sampleNames = "s", geneAnnotation = geneAnnotation, genomeAnnotation = genomeAnnotation,
  bcTag = "CB", gsubExpression = NULL, bamFlag = list(isMinusStrand = FALSE, isProperPair = TRUE),
  minTSS = 0, minFrags = 1, maxFrags = 1e9, addTileMat = TRUE, addGeneScoreMat = FALSE, force = TRUE,
  TileMatParams = list(tileSize = 500, binarize = FALSE), excludeChr = c("chrM", "chrY"),
  offsetPlus = 4, offsetMinus = -5, subThreading = FALSE, nChunk = 1)  # nChunk = 1: with chunks, ArchR counts reads overlapping a chunk border twice
for (b in c(FALSE, TRUE)) {
  m <- assay(getMatrixFromArrow(af, useMatrix = "TileMatrix", binarize = b))
  writeMM(m, file.path(OUT, if (b) "tiles_bin.mtx" else "tiles_raw.mtx"))
}
writeLines(colnames(m), file.path(OUT, "cells.txt"))
