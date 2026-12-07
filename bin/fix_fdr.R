#!/usr/bin/env Rscript
# Corrected FDR (corrected arms). HYENA keeps genes with Estimate > 0, halves the empirical P
# (p.emp.onesided = p.emp / 2) and applies BH over the positive-estimate genes only, i.e. about M/2
# P values that are Uniform(0, 0.5) under the null: FDR < 0.1 there is ~ one-sided FDR < 0.2. Here BH is
# taken over all M tested genes (positive + negative estimate); negative-estimate genes have one-sided
# P > 0.5 and rank last, so p.adjust(..., n = M) on the positive genes equals BH over all M.
# HYENA's value is kept as p.emp.fdr.hyena; p.emp.fdr (used by setpc.R) becomes the corrected one.
# Args: adj.txt posEstimate.txt negEstimate.txt
a <- commandArgs(TRUE)
x <- read.delim(a[1], check.names = FALSE)
M <- nrow(read.delim(a[2])) + nrow(read.delim(a[3]))
x$p.emp.fdr.hyena <- x$p.emp.fdr
x$p.emp.fdr <- p.adjust(x$p.emp.onesided, method = "fdr", n = M)
write.table(x, a[1], sep = "\t", row.names = FALSE, quote = FALSE)
cat("genes tested (pos + neg):", M, "; FDR < 0.1 HYENA:", sum(x$p.emp.fdr.hyena < 0.1), "corrected:", sum(x$p.emp.fdr < 0.1), "\n")
