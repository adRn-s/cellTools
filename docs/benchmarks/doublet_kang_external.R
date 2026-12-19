#!/usr/bin/env Rscript
# scDblFinder or DoubletFinder on the cells of one Kang sample that cellQC-rna kept (doublet_kang_pbmc.md).
#   Rscript doublet_kang_external.R SAMPLE_DIR scdblfinder|doubletfinder [seeds...]
# SAMPLE_DIR is the work dir of doublet_kang_pbmc.py (matrix.mtx.gz, barcodes.tsv.gz, runs_s0_auto/rna.doublet_scores.tsv).
# Writes SAMPLE_DIR/external_<tool>.tsv: barcode, seed, score, call.
# Defaults only: scDblFinder(sce); DoubletFinder pN 0.25, 10 PCs, pK = max BCmetric of the sweep, nExp = 6% of the cells
# (the default expected rate of cellDoublet-rna). Labels are not used.
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]
tool <- match.arg(args[2], c("scdblfinder", "doubletfinder"))
seeds <- if (length(args) > 2) as.integer(args[-(1:2)]) else 0:2
suppressPackageStartupMessages({
  library(Matrix)
  if (tool == "scdblfinder") {
    library(SingleCellExperiment)
    library(scDblFinder)
  } else {
    library(Seurat)
    library(DoubletFinder)
  }
})

m <- readMM(gzfile(file.path(d, "matrix.mtx.gz")))
bc <- readLines(file.path(d, "barcodes.tsv.gz"))
genes <- read.delim(file.path(d, "features.tsv.gz"), header = FALSE, stringsAsFactors = FALSE)
colnames(m) <- bc
rownames(m) <- make.unique(genes[[2]])
keep <- read.delim(file.path(d, "runs_s0_auto", "rna.doublet_scores.tsv"))$barcode
m <- as(m[, keep, drop = FALSE], "CsparseMatrix")
cat(ncol(m), "cells,", nrow(m), "genes\n")

out <- list()
if (tool == "scdblfinder") {
  for (s in seeds) {
    set.seed(s)
    sce <- scDblFinder(SingleCellExperiment(list(counts = m)))
    out[[length(out) + 1]] <- data.frame(barcode = colnames(m), seed = s, score = sce$scDblFinder.score,
                                         call = sce$scDblFinder.class == "doublet")
  }
} else {
  seu <- CreateSeuratObject(m)
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, nfeatures = 2000, verbose = FALSE)
  seu <- ScaleData(seu, verbose = FALSE)
  seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
  sweep <- paramSweep(seu, PCs = 1:10, sct = FALSE, num.cores = 4)
  bcmvn <- find.pK(summarizeSweep(sweep, GT = FALSE))
  pk <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
  cat("pK", pk, "\n")
  n_exp <- round(0.06 * ncol(m))
  for (s in seeds) {
    set.seed(s)
    df <- doubletFinder(seu, PCs = 1:10, pN = 0.25, pK = pk, nExp = n_exp, reuse.pANN = NULL, sct = FALSE)
    pann <- grep("^pANN", colnames(df@meta.data), value = TRUE)
    cls <- grep("^DF.classifications", colnames(df@meta.data), value = TRUE)
    out[[length(out) + 1]] <- data.frame(barcode = colnames(m), seed = s, score = df@meta.data[[pann[length(pann)]]],
                                         call = df@meta.data[[cls[length(cls)]]] == "Doublet")
  }
}
write.table(do.call(rbind, out), file.path(d, paste0("external_", tool, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
