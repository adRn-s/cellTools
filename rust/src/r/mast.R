# MAST hurdle test of one contrast, run by cellMarkers-rs (--test mast).
# Rscript --vanilla mast.R <dir> <threads>
#   <dir>/expr.mtx   MatrixMarket, tested genes x contrast cells, log-normalised values (zeros omitted)
#   <dir>/cells.tsv  columns group (A or B) and cdr (count of store genes detected in the cell)
# Writes <dir>/result.tsv, one row per tested gene in input order: p (hurdle LRT on the group
# coefficient, 2 d.f.), absz (|z| equivalent of p, two-sided), failed (1 when the fit did not
# converge; then p = 1 and absz = 0).
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
options(mc.cores = as.integer(args[2]))
suppressPackageStartupMessages({
  library(MAST)
  library(Matrix)
})
expr <- as.matrix(readMM(file.path(dir, "expr.mtx")))
cells <- read.delim(file.path(dir, "cells.tsv"), stringsAsFactors = FALSE)
G <- nrow(expr)
ids <- as.character(seq_len(G))
cell_ids <- as.character(seq_len(ncol(expr)))
dimnames(expr) <- list(ids, cell_ids)
cData <- data.frame(wellKey = cell_ids, group = factor(cells$group, levels = c("A", "B")),
                    cdr = as.numeric(scale(cells$cdr)), row.names = cell_ids)
fData <- data.frame(primerid = ids, row.names = ids)
sca <- FromMatrix(expr, cData, fData)
fit <- zlm(~ group + cdr, sca)
dt <- summary(fit, doLRT = "groupB")$datatable
h <- dt[dt$component == "H" & dt$contrast == "groupB", ]
pos <- as.integer(h$primerid)
pv <- h[["Pr(>Chisq)"]]
ok <- is.finite(pv)
p <- rep(1, G)
failed <- rep(1L, G)
p[pos[ok]] <- pv[ok]
failed[pos[ok]] <- 0L
absz <- qnorm(pmax(p, .Machine$double.xmin) / 2, lower.tail = FALSE)
write.table(data.frame(p = sprintf("%.17g", p), absz = sprintf("%.17g", absz), failed = failed),
            file.path(dir, "result.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
