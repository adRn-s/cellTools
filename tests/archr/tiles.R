# Usage: Rscript tiles.R <fragments.tsv.gz> <gtf> <contig> <contig_length> <outdir>
# Builds an ArchR ArrowFile (no cell/TSS filtering, offsets n/a for fragment files) and writes the TileMatrix
# (500 bp, excludeChr chrM,chrY) raw and binarized as MatrixMarket (tiles x cells) plus cell names.
suppressMessages({library(ArchR); library(rtracklayer); library(GenomicRanges); library(Matrix)})
a <- commandArgs(TRUE); FR <- a[1]; GTF <- a[2]; CH <- a[3]; LEN <- as.integer(a[4]); OUT <- a[5]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); setwd(OUT); addArchRThreads(threads = 2)
gtf <- import(GTF, format = "gtf"); gtf <- gtf[seqnames(gtf) == CH]; seqlevels(gtf) <- CH
g <- gtf[gtf$type == "gene"]; mcols(g) <- DataFrame(symbol = g$gene_name, gene_id = g$gene_id)
ex <- gtf[gtf$type == "exon"]; mcols(ex) <- DataFrame(symbol = ex$gene_name, gene_id = ex$gene_id)
tss <- resize(g, 1, fix = "start"); mcols(tss) <- DataFrame(tx_name = g$gene_id, symbol = g$symbol)
geneAnnotation <- createGeneAnnotation(genes = g, exons = ex, TSS = tss)
cs <- GRanges(CH, IRanges(1, LEN)); seqlengths(cs) <- LEN
genomeAnnotation <- SimpleList(genome = "BSgenome.Hsapiens.UCSC.hg38", chromSizes = cs, blacklist = GRanges())
af <- createArrowFiles(inputFiles = FR, sampleNames = "s", geneAnnotation = geneAnnotation, genomeAnnotation = genomeAnnotation,
  minTSS = 0, minFrags = 1, maxFrags = 1e9, addTileMat = TRUE, addGeneScoreMat = FALSE, force = TRUE,
  TileMatParams = list(tileSize = 500, binarize = FALSE), subThreading = FALSE, excludeChr = c("chrM", "chrY"),
  offsetPlus = 0, offsetMinus = 0)
for (b in c(FALSE, TRUE)) {
  m <- assay(getMatrixFromArrow(af, useMatrix = "TileMatrix", binarize = b))
  writeMM(m, file.path(OUT, if (b) "tiles_bin.mtx" else "tiles_raw.mtx"))
}
writeLines(colnames(m), file.path(OUT, "cells.txt"))
