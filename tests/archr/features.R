# Usage: Rscript features.R <fragments> <gtf> <contig> <length> <flank> <outdir>
# createArrowFiles + addFeatureMatrix on TSS +- flank windows of the GTF `gene` records (1-based, clipped to the
# contig; one row per gene, in GTF order). Writes tss_raw.mtx / tss_bin.mtx (windows x cells) + tss_cells.txt +
# tss_features.txt (gene_id).
suppressMessages({library(ArchR); library(rtracklayer); library(GenomicRanges); library(Matrix)})
a <- commandArgs(TRUE); FR <- a[1]; GTF <- a[2]; CH <- a[3]; LEN <- as.integer(a[4]); FLANK <- as.integer(a[5]); OUT <- a[6]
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
site <- ifelse(as.character(strand(g)) == "+", start(g), end(g))
win <- GRanges(CH, IRanges(pmax(1L, site - FLANK), pmin(LEN, site + FLANK)))
mcols(win)$gene_id <- g$gene_id
proj <- ArchRProject(ArrowFiles = af, outputDirectory = file.path(OUT, "proj"), copyArrows = TRUE,
  geneAnnotation = geneAnnotation, genomeAnnotation = genomeAnnotation)
arrow <- list.files(file.path(OUT, "proj", "ArrowFiles"), full.names = TRUE)[1]
dump <- function(file, binarize) {
  proj <<- addFeatureMatrix(proj, features = win, matrixName = "TssWin", binarize = binarize, force = TRUE)
  m <- getMatrixFromArrow(ArrowFile = arrow, useMatrix = "TssWin", binarize = binarize)
  writeMM(assay(m), file.path(OUT, file))
  rr <- rowRanges(m)
  writeLines(colnames(m), file.path(OUT, "tss_cells.txt"))
  writeLines(paste(as.character(seqnames(rr)), start(rr), end(rr), sep = "\t"), file.path(OUT, "tss_features.txt"))
}
dump("tss_raw.mtx", FALSE)
dump("tss_bin.mtx", TRUE)
