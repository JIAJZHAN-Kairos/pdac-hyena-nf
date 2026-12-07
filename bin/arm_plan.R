#!/usr/bin/env Rscript
# Per-arm run plan from the setup outputs, following Yu et al. 2024:
#   PCs tested: 0 .. n, n = 10% of the sample size, at most 20 (sample size > 200)
#   permutations: 1000, or 100 when more than 10,000 genes are to be tested
#   genes to be tested ~ genes with nearby SVs in >= 5% of tumours (and >= 3) that have expression
# A params override (> 0) replaces the permutation count.
# Args: setup_dir sample_ids.txt n_perm_override [SV frequency cutoff %, default 5]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
ids <- fread(a[2])
N <- nrow(ids)
sv <- fread(file.path(a[1], "intermediate/DAT.sv_mapped_filtered_numSV.txt"), select = c("gene", "num.sv"))
load(file.path(a[1], "intermediate/DAT.exp.Rdata"))
fc <- if (length(a) >= 4) as.numeric(a[4]) / 100 else 0.05
el <- sv[num.sv >= max(3, fc * N) & num.sv <= 0.9 * N & gene %in% colnames(fpkm.qn.t)]
npc <- min(floor(0.1 * N), 20L)
nperm <- if (nrow(el) > 10000) 100L else 1000L
ov <- as.integer(a[3]); if (!is.na(ov) && ov > 0) nperm <- ov
fwrite(data.table(samples = N, genes_mapped = nrow(sv), genes_eligible = nrow(el), npc_max = npc, n_perm = nperm),
       "plan.tsv", sep = "\t")
cat(npc, nperm, "\n", file = "plan.txt")
