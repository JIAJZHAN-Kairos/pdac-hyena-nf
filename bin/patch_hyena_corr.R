#!/usr/bin/env Rscript
# Corrected-mode HYENA (full_corr arms only; the published arms use R/ and R_fast/ unchanged).
#   HYENA.R      : every gene uses the first n PCs. The original drops, per gene, PCs whose Wilcoxon P
#                  against SV status is <= 0.1; in permutations that removes high-variance PCs from the
#                  model in the draws that happen to correlate with SV status and inflates the null tail.
#                  Also the result-preserving parts of the speed patch (drop = FALSE, >= 3 sv / no_sv
#                  prefilter).
#   normal_score.R: qqnorm breaks ties (e.g. zeros) by sample order, the same order for every gene, which
#                  puts a shared artificial axis into the PCA; ties are broken at random (seeded) instead.
# Args: R_dir_original R_dir_corrected
a <- commandArgs(TRUE)
s <- readLines(file.path(a[1], "HYENA.R"))
rep1 <- function(s, old, new) { i <- which(s == old); stopifnot(length(i) == 1); c(s[seq_len(i - 1)], new, s[(i + 1):length(s)]) }
s <- rep1(s, "  test.result <- apply(pca.ind, 2, check.pca)",
          "  test.result <- setNames(rep(1, ncol(pca.ind)), colnames(pca.ind)) # corrected: no per-gene PC exclusion")
s <- rep1(s, "  pca.ind.temp <- pca.ind[,keep]", "  pca.ind.temp <- pca.ind[, keep, drop = FALSE]")
s <- rep1(s, "dat.svmapped <- dat.svmapped[,keep]",
          c("dat.svmapped <- dat.svmapped[,keep]",
            "n_sv_raw <- colSums(dat.svmapped == \"sv\", na.rm = TRUE); n_nosv_raw <- colSums(dat.svmapped == \"no_sv\", na.rm = TRUE)",
            "dat.svmapped <- dat.svmapped[, n_sv_raw >= 3 & n_nosv_raw >= 3, drop = FALSE]",
            "print(paste0(\"genes with >=3 sv and >=3 no_sv donors: \", ncol(dat.svmapped)))"))
writeLines(s, file.path(a[2], "HYENA.R"))
n <- readLines(file.path(a[1], "normal_score.R"))
n <- rep1(n, "  y <- qqnorm(y, plot.it = FALSE)$x",
          "  y <- qnorm(ppoints(length(y))[rank(y, ties.method = \"random\")]) # corrected: random tie-breaking")
n <- rep1(n, "fpkm.qn.t.ns <- apply(fpkm.qn.t, 2, ns_transform)",
          c("set.seed(20261207)", "fpkm.qn.t.ns <- apply(fpkm.qn.t, 2, ns_transform)"))
writeLines(n, file.path(a[2], "normal_score.R"))
