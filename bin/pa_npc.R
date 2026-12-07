#!/usr/bin/env Rscript
# Number of expression PCs fixed in advance by Horn's parallel analysis (corrected arms): PCs of the
# normal-score matrix (same uncentred prcomp as normal_score.R) whose eigenvalue exceeds the 95th
# percentile of eigenvalues from matrices with each gene's values permuted independently (10 draws).
# This choice does not look at SV hits; setpc.R's rule is still reported alongside.
# Args: DAT.exp.Rdata out.tsv npc_max
a <- commandArgs(TRUE)
load(a[1])
X <- fpkm.qn.t.ns
X <- X[, apply(X, 2, function(v) sd(v) > 0), drop = FALSE]
K <- 40L
ev <- prcomp(X, center = FALSE, scale. = FALSE, rank. = K)$sdev[1:K]^2
set.seed(20261207)
null <- replicate(10, prcomp(apply(X, 2, sample), center = FALSE, scale. = FALSE, rank. = K)$sdev[1:K]^2)
thr <- apply(null, 1, quantile, 0.95)
above <- ev > thr
k <- if (all(above)) K else which(!above)[1] - 1L
k_use <- min(k, as.integer(a[3]))
write.table(data.frame(pc = 1:K, eigen = ev, null95 = thr, var_pct = 100 * ev / sum(X^2)),
            sub("\\.tsv$", "_eigen.tsv", a[2]), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(pa_npc = k, npc_used = k_use, npc_max = as.integer(a[3]), genes = ncol(X), samples = nrow(X)),
            a[2], sep = "\t", row.names = FALSE, quote = FALSE)
cat("parallel analysis PCs:", k, "-> used", k_use, "\n")
