# Usage: Rscript peaks.R <fragments> <gtf> <peaks.bed> <contig> <length> <outdir>
# createArrowFiles + addPeakSet/addPeakMatrix from our peaks BED (filtered to contig). Writes, as MatrixMarket
# (peaks x cells): peaks_raw.mtx (ArchR default ceiling = 4), peaks_uncapped.mtx (ceiling = 1e9), peaks_bin.mtx.
suppressMessages({library(ArchR); library(rtracklayer); library(GenomicRanges); library(Matrix)})
a <- commandArgs(TRUE); FR <- a[1]; GTF <- a[2]; PEAKS <- a[3]; CH <- a[4]; LEN <- as.integer(a[5]); OUT <- a[6]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); setwd(OUT); addArchRThreads(threads = 2)
gtf <- import(GTF, format = "gtf"); gtf <- gtf[seqnames(gtf) == CH]; seqlevels(gtf) <- CH
g <- gtf[gtf$type == "gene"]; mcols(g) <- DataFrame(symbol = g$gene_name, gene_id = g$gene_id)
ex <- gtf[gtf$type == "exon"]; mcols(ex) <- DataFrame(symbol = ex$gene_name, gene_id = ex$gene_id)
tss <- resize(g, 1, fix = "start"); mcols(tss) <- DataFrame(tx_name = g$gene_id, symbol = g$symbol)
geneAnnotation <- createGeneAnnotation(genes = g, exons = ex, TSS = tss)
cs <- GRanges(CH, IRanges(1, LEN)); seqlengths(cs) <- LEN
genomeAnnotation <- SimpleList(genome = "BSgenome.Hsapiens.UCSC.hg38", chromSizes = cs, blacklist = GRanges())
af <- createArrowFiles(inputFiles = FR, sampleNames = "s", geneAnnotation = geneAnnotation, genomeAnnotation = genomeAnnotation,
  minTSS = 0, minFrags = 1, maxFrags = 1e9, addTileMat = FALSE, addGeneScoreMat = FALSE, force = TRUE,
  excludeChr = c("chrM", "chrY"), offsetPlus = 0, offsetMinus = 0)
peaks <- import(PEAKS, format = "bed"); peaks <- peaks[seqnames(peaks) == CH]; seqlevels(peaks) <- CH
proj <- ArchRProject(ArrowFiles = af, outputDirectory = file.path(OUT, "proj"), copyArrows = TRUE,
  geneAnnotation = geneAnnotation, genomeAnnotation = genomeAnnotation)
proj <- addPeakSet(proj, peakSet = peaks, force = TRUE)
arrow <- list.files(file.path(OUT, "proj", "ArrowFiles"), full.names = TRUE)[1]
dump <- function(file, binarize, ceiling, features = FALSE) {
  proj <<- addPeakMatrix(proj, force = TRUE, binarize = binarize, ceiling = ceiling)
  m <- getMatrixFromArrow(ArrowFile = arrow, useMatrix = "PeakMatrix", binarize = binarize)
  writeMM(assay(m), file.path(OUT, file))
  if (features) {
    writeLines(colnames(m), file.path(OUT, "peaks_cells.txt"))
    rr <- rowRanges(m)
    writeLines(paste(as.character(seqnames(rr)), start(rr) - 1L, end(rr), sep = "\t"), file.path(OUT, "peaks_features.txt"))
  }
}
dump("peaks_raw.mtx", FALSE, 4, features = TRUE)
dump("peaks_uncapped.mtx", FALSE, 10^9)
dump("peaks_bin.mtx", TRUE, 4)
