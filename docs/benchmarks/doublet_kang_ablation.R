#!/usr/bin/env Rscript
# scDblFinder component ablation on the cells of one Kang sample that cellQC-rna kept (doublet_kang_ablation.md).
#   Rscript doublet_kang_ablation.R SAMPLE_DIR [seeds...]
# Writes SAMPLE_DIR/$ABL_OUT (default ablation.tsv); ABL_ONLY=a,b runs only those variants. Columns: barcode, variant, seed, score, call. Every variant changes one scDblFinder argument from the defaults.
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]
seeds <- if (length(args) > 1) as.integer(args[-1]) else 0:2
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(scDblFinder)
})
m <- readMM(gzfile(file.path(d, "matrix.mtx.gz")))
colnames(m) <- readLines(file.path(d, "barcodes.tsv.gz"))
genes <- read.delim(file.path(d, "features.tsv.gz"), header = FALSE, stringsAsFactors = FALSE)
rownames(m) <- make.unique(genes[[2]])
keep <- read.delim(file.path(d, "runs_s0_auto", "rna.doublet_scores.tsv"))$barcode
m <- as(m[, keep, drop = FALSE], "CsparseMatrix")
cat(ncol(m), "cells,", nrow(m), "genes\n")

variants <- list(
  default = list(),                                     # random artificial doublets (clusters = NULL), xgboost, iter = 3, dbr from the cell count
  iter1 = list(iter = 1),                               # one round, no retraining on called doublets
  weighted = list(score = "weighted"),                  # cxds + neighbour ratio, no classifier
  dbr6 = list(dbr = 0.06),                              # expected rate 6% (the rate of cellDoublet-rna), calls only
  cluster_xgb = list(clusters = TRUE)                   # artificial doublets only between fast clusters, xgboost kept
)
only <- Sys.getenv("ABL_ONLY")  # comma list of variants to run; empty = all
if (nzchar(only)) variants <- variants[strsplit(only, ",")[[1]]]
out_file <- Sys.getenv("ABL_OUT", "ablation.tsv")
out <- list()
for (v in names(variants)) {
  for (s in seeds) {
    set.seed(s)
    sce <- tryCatch(do.call(scDblFinder, c(list(SingleCellExperiment(list(counts = m))), variants[[v]])),
                    error = function(e) { cat("FAILED", v, s, conditionMessage(e), "\n"); NULL })
    if (is.null(sce)) next
    out[[length(out) + 1]] <- data.frame(barcode = colnames(m), variant = v, seed = s, score = sce$scDblFinder.score,
                                         call = sce$scDblFinder.class == "doublet")
    cat(v, s, "calls", sum(sce$scDblFinder.class == "doublet"), "\n")
    write.table(do.call(rbind, out), file.path(d, out_file), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
write.table(do.call(rbind, out), file.path(d, out_file), sep = "\t", quote = FALSE, row.names = FALSE)
