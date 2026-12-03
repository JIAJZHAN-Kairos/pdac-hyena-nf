#!/usr/bin/env Rscript
# HYENA pmt_exp.R with a seed, and optionally within-batch shuffling.
#   global : sample(ids) over the whole cohort (pmt_exp.R as published)
#   batch  : ids shuffled within each RNA batch (corrected model; keeps the batch structure that the
#            batch covariate absorbs)
# Sample ids of the expression matrix, normal scores and PC scores are relabelled together, as in pmt_exp.R.
# Args: exp.Rdata out.Rdata seed global|batch batch.txt
a <- commandArgs(TRUE)
load(a[1])
set.seed(as.integer(a[3]))
ids <- rownames(fpkm.qn.t)
if (a[4] == "global") {
  ids_permuted <- sample(ids)
} else if (a[4] == "batch") {
  b <- read.delim(a[5], stringsAsFactors = FALSE)
  grp <- b$batch[match(ids, b$aliquot_id_rnaseq)]
  stopifnot(!anyNA(grp))
  ids_permuted <- ids
  for (g in unique(grp)) { k <- which(grp == g); ids_permuted[k] <- ids[k][sample.int(length(k))] }
} else stop("mode must be global or batch")
rownames(fpkm.qn.t) <- ids_permuted
rownames(fpkm.qn.t.ns) <- ids_permuted
rownames(pca.prcomp$x) <- ids_permuted
save(fpkm.qn.t, fpkm.qn.t.ns, pca.prcomp, file = a[2])
