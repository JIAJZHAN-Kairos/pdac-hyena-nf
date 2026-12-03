#!/usr/bin/env Rscript
# Arm summary: PC tally (setpc.R), final candidate list, and the paper's TOB1-AS1 claim checked in every
# PC setting (estimate, P, empirical P, FDR) together with its SV carriers.
# Args: arm setup_dir sig_file adj_files...
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
arm <- a[1]; S <- a[2]; sig <- a[3]; adj <- a[-(1:3)]
genes_of_interest <- c("TOB1-AS1", "TOB1", "MYC", "TERT", "BCL2", "IGF2BP3", "KRAS", "GATA6", "MIR21")
res <- rbindlist(lapply(adj, function(f) {
  x <- fread(f); x[, npc := as.integer(sub(".*_PC([0-9]+)_posEstimate_adj.txt$", "\\1", basename(f)))]; x
}), fill = TRUE)
fwrite(res[gene_name %in% genes_of_interest][order(gene_name, npc)], paste0(arm, ".genes_of_interest_by_PC.tsv"), sep = "\t")
s <- fread(sig)
s[, arm := arm]
fwrite(s, paste0(arm, ".candidates.tsv"), sep = "\t")
sv <- fread(file.path(S, "intermediate/DAT.sv_mapped_filtered_numSV.txt"))
ids <- setdiff(names(sv), c("gene", "num.sv", "num.nosv"))
carriers <- function(g) { r <- sv[gene == g]; if (!nrow(r)) return(""); paste(ids[unlist(r[, ids, with = FALSE]) == "sv"], collapse = ",") }
ann <- fread(file.path(S, "tss_windows.txt"))
goi <- ann[gene_name %in% c(genes_of_interest, s$gene_name), .(gene_id, gene_name)]
goi[, `:=`(n_carriers = vapply(gene_id, function(g) sum(unlist(sv[gene == g, ids, with = FALSE]) == "sv"), 1L),
           carriers = vapply(gene_id, carriers, ""))]
fwrite(goi, paste0(arm, ".carriers.tsv"), sep = "\t")
cat(arm, ": candidates", nrow(s), "\n")
print(res[gene_name == "TOB1-AS1", .(npc, Ratio, Freq, Estimate, pvalue, p.emp, p.emp.fdr)])
