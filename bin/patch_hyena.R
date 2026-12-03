#!/usr/bin/env Rscript
# Speed patch for HYENA.R (638abc7), result-preserving.
# Per gene, HYENA.R runs a Wilcoxon test of SV status against EVERY principal component (one PC per
# sample) and then uses the first n PCs with P > 0.1. The patch tests PCs in order and stops once n such
# PCs are found (none when the run has no PCs), which yields the same n PCs and the same regression.
# pca.ind[, keep] gets drop = FALSE so that a single kept PC stays a data frame (the original always
# kept many PCs, so it never met that case).
# Genes with fewer than 3 "sv" or 3 "no_sv" donors in the SV matrix are dropped before the per-gene loop:
# the loop skips them anyway (at least 3 per group after NA and CN filtering, which only remove donors),
# and FDR is computed over the tested genes only. In the pilot this was ~2/3 of the mapped genes.
# The pipeline checks patched against original output (VERIFY_PATCH).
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
old3 <- "dat.svmapped <- dat.svmapped[,keep]"
new3 <- c(old3,
          "n_sv_raw <- colSums(dat.svmapped == \"sv\", na.rm = TRUE); n_nosv_raw <- colSums(dat.svmapped == \"no_sv\", na.rm = TRUE)",
          "dat.svmapped <- dat.svmapped[, n_sv_raw >= 3 & n_nosv_raw >= 3, drop = FALSE]",
          "print(paste0(\"genes with >=3 sv and >=3 no_sv donors: \", ncol(dat.svmapped)))")
i3 <- which(s == old3)
stopifnot(length(i3) == 1, i3 < which(s == new1[1]))
s <- c(s[seq_len(i3 - 1)], new3, s[(i3 + 1):length(s)])
writeLines(s, a[2])
