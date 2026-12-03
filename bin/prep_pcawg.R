#!/usr/bin/env Rscript
# HYENA inputs for the paper's PCAWG pancreatic cohort (GRCh37, GENCODE v19), as in Yu et al. 2024:
#   tumours: PCAWG RNA-seq metadata histology Panc-AdenoCA, is_tumour, WGS whitelist, with a matched WGS
#            aliquot that has a consensus SV BEDPE and a consensus purity
#   exp.txt     : PCAWG joint FPKM (TopHat2/STAR average, htseq-count, GENCODE v19), the paper's input
#   cna.txt     : PCAWG consensus gene-level total CN (by_gene 170214), symbol -> HYENA hg19 gene_id
#                 (genes without a row get no CN term, as in HYENA)
#   purity.txt  : PCAWG consensus purity
#   clindat.txt : donor_sex, donor_age_at_diagnosis from the RNA-seq metadata (PCAWG clinical), cancer_type
#   bedpe/      : PCAWG consensus SV BEDPE, unchanged (gunzipped, <wgs aliquot>.bedpe)
# Args: fpkm.tsv.gz rnaseq_metadata.tsv.gz pcawg_sv.tgz cov_dir annot_hg19.txt
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
md <- fread(a[2])
hcol <- grep("histology_abbrev", names(md), value = TRUE)[1]
md <- md[get(hcol) == "Panc-AdenoCA" & is_tumour == "yes" & wgs_white_black_gray == "Whitelist"]
md <- md[!is.na(matched_wgs_aliquot_id) & matched_wgs_aliquot_id != ""]
lst <- untar(a[3], list = TRUE)
svf <- grep("\\.bedpe\\.gz$", lst, value = TRUE)
md[, sv_file := svf[match(matched_wgs_aliquot_id, sub("\\..*", "", basename(svf)))]]
pp <- fread(file.path(a[4], "pcawg", "consensus.20170217.purity.ploidy.txt.gz"))
md <- md[!is.na(sv_file) & matched_wgs_aliquot_id %in% pp$samplename]
md <- md[!duplicated(icgc_donor_id)]
hdr <- names(fread(cmd = paste("gzip -dc", shQuote(a[1]), "| head -1")))
md <- md[aliquot_id %in% hdr]
cat("tumours:", nrow(md), "\n")

dir.create("bedpe")
untar(a[3], files = md$sv_file, exdir = "sv_raw")
for (i in seq_len(nrow(md))) {
  b <- fread(cmd = paste("gzip -dc", shQuote(file.path("sv_raw", md$sv_file[i]))),
             colClasses = list(character = c("chrom1", "chrom2")))
  fwrite(b, file.path("bedpe", paste0(md$matched_wgs_aliquot_id[i], ".bedpe")), sep = "\t")
}

ex <- fread(cmd = paste("gzip -dc", shQuote(a[1])), select = c(hdr[1], md$aliquot_id))
setnames(ex, 1, "gene_id")
an <- fread(a[5])
cat("expression genes:", nrow(ex), " in HYENA hg19 annotation:", sum(ex$gene_id %in% an$gene_id), "\n")
fwrite(ex, "exp.txt", sep = "\t")

f <- file.path(a[4], "pcawg", "all_samples.consensus_CN.by_gene.170214.txt.gz")
x <- fread(cmd = paste("gzip -dc", shQuote(f)), select = c("Gene Symbol", md$matched_wgs_aliquot_id))
setnames(x, "Gene Symbol", "symbol"); x[, symbol := sub("\\|.*", "", symbol)]
an1 <- an[TYPE == "gene", .(gene_id, gene_name)][, if (.N == 1) .SD, by = gene_name]
x <- x[symbol %in% an1$gene_name & !duplicated(symbol)]
x[, symbol := an1$gene_id[match(symbol, an1$gene_name)]]
setnames(x, "symbol", "gene_id")
fwrite(x, "cna.txt", sep = "\t", na = "NA")

fwrite(pp[match(md$matched_wgs_aliquot_id, samplename), .(samplename, purity)], "purity.txt", sep = "\t")
fwrite(md[, .(submitter_donor_id = icgc_donor_id, donor_sex, donor_age_at_diagnosis = as.numeric(donor_age_at_diagnosis),
              cancer_type = "PACA")], "clindat.txt", sep = "\t", na = "NA")
fwrite(md[, .(submitter_donor_id = icgc_donor_id, aliquot_id_wgs = matched_wgs_aliquot_id,
              aliquot_id_wgs_norm = matched_wgs_aliquot_id, aliquot_id_rnaseq = aliquot_id)], "sample_ids.txt", sep = "\t")
fwrite(md[, .(aliquot_id_rnaseq = aliquot_id, batch = "PACA-AU")], "batch.txt", sep = "\t")
fwrite(md[, .(icgc_donor_id, submitted_donor_id, rna = aliquot_id, wgs = matched_wgs_aliquot_id, donor_sex,
              donor_age_at_diagnosis, sv_file)], "donors.tsv", sep = "\t")
fwrite(data.table(item = c("tumours", "genes_expression", "genes_cn"), value = c(nrow(md), nrow(ex), nrow(x))),
       "prep_summary.tsv", sep = "\t")
