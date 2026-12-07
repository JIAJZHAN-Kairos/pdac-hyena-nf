#!/usr/bin/env Rscript
# HYENA inputs for our cohort (GRCh38). One tumour RNA per patient (rna_sample_sheet = the GECCO /
# PLXNB2 sheet), SVs from Esvee or PCAWG consensus, purity + gene CN from PURPLE or PCAWG consensus.
# Donors kept: SV (esvee/pcawg) and RNA in the five batches and purity/CN available.
#   exp.txt      : FPKM = count / (union exon length kb, GENCODE v41) / (library size in M); rows = HYENA
#                  hg38 gene_id (mapped by unique gene symbol), columns = RNA id (<patient>R)
#   cna.txt      : total CN per gene (PURPLE (min+max)/2 or PCAWG consensus by_gene). A gene without a value
#                  in a donor takes the value of the nearest gene (TSS distance, same chromosome) that has
#                  one in that donor, so that a gene is never dropped for a whole platform by na.omit.
#   purity.txt   : samplename = WGS id (<patient>)
#   clindat.txt  : submitter_donor_id, donor_sex (PURPLE gender / PCAWG clinical), donor_age_at_diagnosis
#                  (NA: not available for most local donors; age is not used), cancer_type = RNA batch
#   sample_ids.txt, batch.txt (RNA id -> batch, for within-batch permutation)
# Sample order is shuffled with a fixed seed (HYENA's normal score breaks ties by sample order).
# Args: counts.tsv.gz sample_sheet.tsv sv_manifest.tsv cov_dir gtf.gz annot_hg38.txt pcawg_sample_sheet.tsv
#       pcawg_donor_clinical.tsv.gz seed [batches to exclude, comma-separated (sensitivity runs)]
#       [corrected-mode options, comma-separated] [file of ICGC submitter ids to exclude]
# Corrected-mode options (full_corr arms; all off for the published arms):
#   relcn   : CN covariate = 2 * CN / tumour ploidy (quantile normalisation removes genome-wide ploidy, so
#             expression follows relative, not absolute, copy number); ploidy goes into the clinical
#             table's age column so that HYENA --age adds it as a covariate (age itself is not available)
#   minexp25: keep genes with FPKM > 0 in at least 25% of donors
#   indep   : drop donors whose ICGC submitter id (ICGC_####) is in the exclusion file (the PCAWG
#             discovery donors of Yu et al.), so that the arm is independent of the paper
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
set.seed(as.integer(a[9]))
batches <- c("local_HMF", "local_internal", "local_APGI", "icgc_paca_ca_CAWTS", "icgc_paca_au")
if (length(a) >= 10 && nzchar(a[10])) {
  ex <- strsplit(a[10], ",")[[1]]
  stopifnot(all(ex %in% batches))
  batches <- setdiff(batches, ex)
  message("excluded batches: ", paste(ex, collapse = ", "))
}
opts <- if (length(a) >= 11 && nzchar(a[11])) strsplit(a[11], ",")[[1]] else character(0)
stopifnot(all(opts %in% c("relcn", "minexp25", "indep")))

ss <- fread(a[2]); svm <- fread(a[3]); cov <- fread(file.path(a[4], "cov_manifest.tsv"))
svm <- svm[format %in% c("esvee", "pcawg")]
cov <- cov[cn_type %in% c("purple", "pcawg")]
ss <- ss[batch %in% batches & patient %in% svm$donor & patient %in% cov$patient]
stopifnot(!anyDuplicated(ss$patient))
if ("indep" %in% opts) {
  disc <- grep("^#", readLines(a[12]), value = TRUE, invert = TRUE)
  icgc <- regmatches(ss$col, regexpr("ICGC_[0-9]{4}", ss$col))
  icgc_all <- rep(NA_character_, nrow(ss)); icgc_all[grepl("ICGC_[0-9]{4}", ss$col)] <- icgc
  drop <- !is.na(icgc_all) & icgc_all %in% disc
  message("indep: dropped ", sum(drop), " PCAWG discovery donors")
  fwrite(data.table(patient = ss$patient[drop], icgc = icgc_all[drop], batch = ss$batch[drop]), "indep_dropped.tsv", sep = "\t")
  ss <- ss[!drop]
}
cov <- cov[match(ss$patient, patient)]

## annotation, gene lengths
an <- fread(a[6])
an <- an[TYPE == "gene"]
an[, sym_n := .N, by = gene_name]
g <- fread(cmd = paste("gzip -dc", shQuote(a[5]), "| awk -F'\\t' '$3==\"exon\"'"), header = FALSE, sep = "\t",
           select = c(1, 4, 5, 9))
g[, symbol := sub('.*gene_name "([^"]+)".*', "\\1", V9)]
g[, ensg := sub("\\..*", "", sub('.*gene_id "([^"]+)".*', "\\1", V9))]
g <- g[!grepl("_PAR_Y", V9)]
len <- g[, { r <- IRanges::reduce(IRanges::IRanges(V4, V5)); .(len = sum(IRanges::width(r))) }, by = .(ensg, symbol)]
len <- len[, if (.N == 1) .SD, by = symbol]

## expression
cnt <- fread(cmd = paste("gzip -dc", shQuote(a[1])))
setnames(cnt, 1, "symbol")
mat <- as.matrix(cnt[, ss$col, with = FALSE]); rownames(mat) <- cnt$symbol
lib <- colSums(mat)
an1 <- an[sym_n == 1]
an1[, ensg := sub("\\..*", "", gene_id)]
keep <- intersect(rownames(mat), an1$gene_name)
keep <- keep[keep %in% len$symbol]
# the symbol must name the same Ensembl gene in GENCODE v41 and in the HYENA annotation
keep <- keep[an1$ensg[match(keep, an1$gene_name)] == len$ensg[match(keep, len$symbol)]]
fpkm <- mat[keep, , drop = FALSE] / (len$len[match(keep, len$symbol)] / 1e3)
fpkm <- sweep(fpkm, 2, lib / 1e6, "/")
if ("minexp25" %in% opts) {
  ok <- rowMeans(fpkm > 0) >= 0.25
  message("minexp25: kept ", sum(ok), " of ", length(ok), " genes")
  fpkm <- fpkm[ok, , drop = FALSE]; keep <- keep[ok]
}
rna_id <- paste0(ss$patient, "R")
colnames(fpkm) <- rna_id
ord <- sample(seq_len(ncol(fpkm)))
fpkm <- fpkm[, ord]; ss <- ss[ord]; cov <- cov[ord]; rna_id <- rna_id[ord]
gid <- an1$gene_id[match(keep, an1$gene_name)]
ex <- data.table(gene_id = gid, round(fpkm, 6))
fwrite(ex, "exp.txt", sep = "\t")

## purity, sex, gene CN
pur <- list(); cnl <- list()
for (i in which(cov$cn_type == "purple")) {
  s <- cov$cn_key[i]; p <- fread(file.path(a[4], "purple_purity", paste0(s, ".purple.purity.tsv")))
  pur[[i]] <- data.table(patient = cov$patient[i], purity = p$purity, ploidy = p$ploidy,
                         sex = fifelse(grepl("^MALE", p$gender), "male", fifelse(p$gender == "FEMALE", "female", NA_character_)))
  x <- fread(file.path(a[4], "purple_cnv_gene", paste0(s, ".purple.cnv.gene.tsv")), select = c("gene", "minCopyNumber", "maxCopyNumber"))
  cnl[[i]] <- x[, .(patient = cov$patient[i], symbol = gene, cn = pmax((minCopyNumber + maxCopyNumber) / 2, 0))]
}
pc <- which(cov$cn_type == "pcawg")
if (length(pc)) {
  pp <- fread(file.path(a[4], "pcawg", "consensus.20170217.purity.ploidy.txt.gz"))
  for (i in pc) {
    r <- pp[samplename == cov$cn_key[i]]
    stopifnot(nrow(r) == 1)
    pur[[i]] <- data.table(patient = cov$patient[i], purity = r$purity, ploidy = r$ploidy, sex = NA_character_)
  }
  f <- file.path(a[4], "pcawg", "all_samples.consensus_CN.by_gene.170214.txt.gz")
  hdr <- names(fread(cmd = paste("gzip -dc", shQuote(f), "| head -1")))
  x <- fread(cmd = paste("gzip -dc", shQuote(f)), select = c("Gene Symbol", intersect(cov$cn_key[pc], hdr)))
  setnames(x, "Gene Symbol", "symbol"); x[, symbol := sub("\\|.*", "", symbol)]
  x <- melt(x, id.vars = "symbol", variable.name = "cn_key", value.name = "cn", variable.factor = FALSE)
  x <- x[is.finite(cn)]
  x <- merge(x, cov[pc, .(cn_key, patient)], by = "cn_key")
  cnl[["pcawg"]] <- x[, .(cn = mean(cn)), by = .(patient, symbol)]
}
pur <- rbindlist(pur)
# PCAWG donor sex: PCAWG donor clinical table via the sample sheet (icgc_donor_id of the WGS aliquot)
if (length(pc)) {
  pss <- fread(a[7])
  cl <- fread(cmd = paste("gzip -dc", shQuote(a[8]), "| sed '1s/^# //'"))
  dmap <- pss[match(cov$cn_key[pc], aliquot_id), icgc_donor_id]
  pur[match(cov$patient[pc], patient), sex := cl$donor_sex[match(dmap, cl$icgc_donor_id)]]
}
cn <- rbindlist(cnl)
cn <- cn[symbol %in% an1$gene_name]
cn[, gene_id := an1$gene_id[match(symbol, an1$gene_name)]]
cn <- cn[, .(cn = mean(cn)), by = .(patient, gene_id)]
# nearest-gene fill within each donor
pos <- an1[match(gid, gene_id), .(gene_id, chr = as.character(CHROM), tss = fifelse(STRAND == "+", START, END))]
setorder(pos, chr, tss)
nearest_fill <- function(tss, v) {
  k <- which(!is.na(v))
  if (!length(k)) return(rep(NA_real_, length(v)))
  if (length(k) == 1) return(rep(v[k], length(v)))
  v[k][findInterval(tss, (tss[k][-1] + tss[k][-length(k)]) / 2) + 1L]
}
cnw <- dcast(cn[gene_id %in% pos$gene_id], gene_id ~ patient, value.var = "cn")
cnw <- cnw[match(pos$gene_id, gene_id)]
cm <- sapply(ss$patient, function(d) {
  v <- if (d %in% names(cnw)) cnw[[d]] else rep(NA_real_, nrow(pos))
  out <- numeric(nrow(pos))
  for (ch in unique(pos$chr)) { j <- which(pos$chr == ch); out[j] <- nearest_fill(pos$tss[j], v[j]) }
  out
})
if ("relcn" %in% opts) {
  pl <- pur$ploidy[match(ss$patient, pur$patient)]
  stopifnot(!anyNA(pl), all(pl > 0))
  cm <- sweep(cm, 2, 2 / pl, "*")
}
cmat <- data.table(gene_id = pos$gene_id, round(cm, 3))
setnames(cmat, c("gene_id", ss$patient))
fwrite(cmat, "cna.txt", sep = "\t")
n_direct <- cn[gene_id %in% gid, .N]

pur <- pur[match(ss$patient, patient)]
fwrite(pur[, .(samplename = patient, purity)], "purity.txt", sep = "\t")
fwrite(data.table(submitter_donor_id = ss$patient, donor_sex = pur$sex,
                  donor_age_at_diagnosis = if ("relcn" %in% opts) round(pur$ploidy, 3) else NA_real_,
                  cancer_type = ss$batch), "clindat.txt", sep = "\t", na = "NA")
fwrite(data.table(submitter_donor_id = ss$patient, aliquot_id_wgs = ss$patient, aliquot_id_wgs_norm = ss$patient,
                  aliquot_id_rnaseq = rna_id), "sample_ids.txt", sep = "\t")
fwrite(data.table(aliquot_id_rnaseq = rna_id, batch = ss$batch), "batch.txt", sep = "\t")
fwrite(data.table(patient = ss$patient, rna_id, batch = ss$batch, sv_format = svm$format[match(ss$patient, svm$donor)],
                  cn_type = cov$cn_type, purity = pur$purity, ploidy = pur$ploidy, sex = pur$sex, libsize = lib[ord]), "donors.tsv", sep = "\t")
S <- data.table(item = c("donors", "genes_expression", "cn_values_direct", "cn_cells_total", "sex_missing"),
                value = c(nrow(ss), length(gid), n_direct, length(cm), sum(is.na(pur$sex))))
fwrite(S, "prep_summary.tsv", sep = "\t"); print(S)
print(table(ss$batch, cov$cn_type))
stopifnot(!anyNA(pur$purity), sum(is.na(pur$sex)) == 0)
