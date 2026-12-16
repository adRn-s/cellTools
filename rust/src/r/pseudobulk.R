# edgeR quasi-likelihood test on sample-level pseudobulk sums, run by cellMarkers-rs (--test pseudobulk).
# Rscript --vanilla pseudobulk.R <dir> <threads> <design>
#   <dir>/counts.mtx     MatrixMarket, all store genes x profiles, summed raw counts
#   <dir>/profiles.tsv   columns sample and side (A or B), one row per profile (column of counts.mtx)
#   <dir>/tested.txt     1-based rows of counts.mtx to test, one per line
#   <design>             "group" (~group) or "sample+group" (~sample+group)
# Writes <dir>/result.tsv, one row per tested gene in input order: p (QL F-test on the group
# coefficient), absz (|z| equivalent of p, two-sided), failed (1 when p is not finite; then p = 1, absz = 0).
# Library sizes and TMM factors use all store genes; the test covers the tested rows only.
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
design_kind <- args[3]
suppressPackageStartupMessages({
  library(edgeR)
  library(Matrix)
})
counts <- as.matrix(readMM(file.path(dir, "counts.mtx")))
prof <- read.delim(file.path(dir, "profiles.tsv"), stringsAsFactors = FALSE)
tested <- scan(file.path(dir, "tested.txt"), what = integer(), quiet = TRUE)
y <- calcNormFactors(DGEList(counts = counts))
grp <- factor(prof$side, levels = c("A", "B"))
smp <- factor(prof$sample)
design <- if (design_kind == "group") model.matrix(~ grp) else model.matrix(~ smp + grp)
y <- y[tested, , keep.lib.sizes = TRUE]
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
p <- glmQLFTest(fit, coef = ncol(design))$table$PValue
ok <- is.finite(p)
p[!ok] <- 1
failed <- as.integer(!ok)
absz <- qnorm(pmax(p, .Machine$double.xmin) / 2, lower.tail = FALSE)
write.table(data.frame(p = sprintf("%.17g", p), absz = sprintf("%.17g", absz), failed = failed),
            file.path(dir, "result.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
