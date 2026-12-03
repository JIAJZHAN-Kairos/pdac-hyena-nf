#!/usr/bin/env Rscript
# Stack per-chromosome mapsv.R outputs into one DAT.sv_mapped_filtered_numSV.txt.
# Only chromosomes with breakpoints are run. A failed call, or an empty output, stops the run: mapsv.R
# drops every pair of a chromosome when no pair lies wholly inside a gene body (merged1[-NULL, ] is
# empty), which must not pass silently.
# Args: chroms.txt mapsv_failed.txt sample_ids.txt out
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
ch <- readLines(a[1]); bad <- if (file.exists(a[2])) readLines(a[2]) else character()
ids <- fread(a[3])$aliquot_id_wgs
out <- list()
for (c in ch) {
  f <- file.path("intermediate/mapsv_chr", paste0("out_", c), paste0("C", c, ".sv_mapped_filtered_numSV.txt"))
  if (c %in% bad || !file.exists(f)) {
    lg <- readLines(file.path("logs", paste0("mapsv_", c, ".log")))
    cat("chromosome", c, "mapsv failed:\n", tail(lg, 5), sep = "\n")
    stop("mapsv.R failed on chromosome ", c)
  }
  x <- fread(f, colClasses = list(character = "gene"))
  if (!nrow(x)) stop("mapsv.R returned no genes for chromosome ", c)
  miss <- setdiff(ids, names(x))
  if (length(miss)) x[, (miss) := "no_sv"]
  out[[c]] <- x[, c("gene", ids, "num.sv", "num.nosv"), with = FALSE]
}
x <- rbindlist(out)
stopifnot(!anyDuplicated(x$gene))
x[, num.sv := rowSums(.SD == "sv"), .SDcols = ids]
x[, num.nosv := length(ids) - num.sv]
fwrite(x, a[4], sep = "\t", quote = FALSE)
s <- data.table(chrom = names(out), genes = vapply(out, nrow, 1L))
fwrite(s, "mapsv_genes_per_chrom.tsv", sep = "\t")
cat("genes with >=1 SV:", nrow(x), " >=5% donors:", sum(x$num.sv >= 0.05 * length(ids)), "\n")
