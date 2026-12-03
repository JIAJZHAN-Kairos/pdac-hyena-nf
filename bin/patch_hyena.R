#!/usr/bin/env Rscript
# Speed patch for HYENA.R (638abc7), result-preserving.
# Per gene, HYENA.R runs a Wilcoxon test of SV status against EVERY principal component (one PC per
# sample) and then uses the first n PCs with P > 0.1. The patch tests PCs in order and stops once n such
# PCs are found (none when the run has no PCs), which yields the same n PCs and the same regression.
# pca.ind[, keep] gets drop = FALSE so that a single kept PC stays a data frame (the original always
# kept many PCs, so it never met that case). The pipeline checks patched against original output.
# Args: HYENA.R(original) HYENA.R(patched)
a <- commandArgs(TRUE)
s <- readLines(a[1])
old1 <- "  test.result <- apply(pca.ind, 2, check.pca)"
new1 <- c("  n_need <- if (opt$PC) opt$npc else 0",
          "  test.result <- c()",
          "  for (k in seq_len(ncol(pca.ind))) {",
          "    if (sum(test.result > 0.1) >= max(n_need, 1)) break",
          "    test.result[colnames(pca.ind)[k]] <- check.pca(pca.ind[, k])",
          "  }")
old2 <- "  pca.ind.temp <- pca.ind[,keep]"
new2 <- "  pca.ind.temp <- pca.ind[, keep, drop = FALSE]"
i1 <- which(s == old1); i2 <- which(s == old2)
stopifnot(length(i1) == 1, length(i2) == 1, i2 > i1)
s <- c(s[seq_len(i1 - 1)], new1, s[(i1 + 1):(i2 - 1)], new2, s[(i2 + 1):length(s)])
writeLines(s, a[2])
