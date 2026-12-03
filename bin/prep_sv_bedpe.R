#!/usr/bin/env Rscript
# SV calls -> one HYENA BEDPE per donor (PCAWG consensus BEDPE layout, GRCh38, chromosome names without "chr").
#   chrom1 start1 end1 chrom2 start2 end2 sv_id pe_support strand1 strand2 svclass svmethod
# HYENA (mapsv.R) reads start1/start2 as the breakpoint positions and strand1/strand2 as breakend
# orientations in the PCAWG sense: "+" = the retained segment lies to the left of the breakpoint
# (deletion = +/-, tandem duplication = -/+, h2hINV = +/+, t2tINV = -/-).
#   esvee : GRCh38 Esvee somatic VCF. FILTER == PASS, SGL and INS dropped, breakends paired by MATEID.
#           Orientation from the BND ALT: an ALT starting with "[" or "]" is "-", otherwise "+"
#           (equal to Esvee's BEOR). Ends sorted so that end 1 is the lower position (same chromosome)
#           or the lower chromosome; svclass from the orientations.
#   pcawg : PCAWG consensus SV 1.6 BEDPE (GRCh37), lifted to GRCh38 end by end (exactly one hit);
#           start = lifted end - 1; an end lifted onto the minus strand has its orientation flipped;
#           PCAWG svclass kept.
# ICGC release-28 project SV calls are NOT used: their chr_from/to_strand fields are not breakend
# orientations (PACA-AU deletions are 1/1, PACA-CA deletions mix 1/1 and -1/1), so HYENA's TSS-side
# rule cannot be applied to them.
# Args: sv_manifest.tsv esvee_vcfs.tar pcawg.tgz hg19ToHg38.over.chain.gz
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer) })
a <- commandArgs(TRUE)
chroms <- c(1:22, "X", "Y")
nchr <- function(x) { x <- sub("^chr", "", as.character(x)); x[x == "23"] <- "X"; x[x == "24"] <- "Y"; x }
cidx <- function(x) match(x, chroms)
man <- fread(a[1])
man <- man[format %in% c("esvee", "pcawg")]
dir.create("bedpe")
info_field <- function(info, key) {
  m <- regmatches(info, regexec(paste0("(^|;)", key, "=([^;]+)"), info))
  vapply(m, function(z) if (length(z) == 3) z[3] else NA_character_, "")
}
cls <- function(c1, c2, s1, s2) fifelse(c1 != c2, "TRA",
  fifelse(s1 == "+" & s2 == "-", "DEL", fifelse(s1 == "-" & s2 == "+", "DUP",
  fifelse(s1 == "+" & s2 == "+", "h2hINV", "t2tINV"))))
audit <- list()

## esvee
untar(a[2], exdir = ".")
es <- man[format == "esvee"]
bed_es <- rbindlist(lapply(seq_len(nrow(es)), function(i) {
  v <- fread(cmd = paste("gzip -dc", shQuote(es$file[i]), "| grep -v '^#'"), header = FALSE, sep = "\t",
             select = c(1, 2, 3, 5, 7, 8), col.names = c("chr", "pos", "id", "alt", "filter", "info"),
             colClasses = list(character = c(1, 3, 5)))
  n_raw <- nrow(v)
  v <- v[filter == "PASS"]
  v[, `:=`(svtype = info_field(info, "SVTYPE"), mate = info_field(info, "MATEID"), beor = info_field(info, "BEOR"))]
  v <- v[!svtype %in% c("SGL", "INS") & !is.na(mate)]
  v[, ori := fifelse(substr(alt, 1, 1) %in% c("[", "]"), "-", "+")]
  stopifnot(all(is.na(v$beor) | (v$beor == "1") == (v$ori == "+")))
  m <- merge(v[, .(id, chr1 = nchr(chr), pos1 = pos, s1 = ori, mate)],
             v[, .(id2 = id, chr2 = nchr(chr), pos2 = pos, s2 = ori, mate2 = mate)], by.x = "mate", by.y = "id2")
  stopifnot(all(m$mate2 == m$id))
  m <- m[id < mate]
  m <- m[chr1 %in% chroms & chr2 %in% chroms]
  sw <- cidx(m$chr1) > cidx(m$chr2) | (m$chr1 == m$chr2 & m$pos1 > m$pos2)
  m[sw, `:=`(chr1 = chr2, pos1 = pos2, s1 = s2, chr2 = chr1, pos2 = pos1, s2 = s1)]
  audit[[es$donor[i]]] <<- data.table(donor = es$donor[i], format = "esvee", records = n_raw, junctions = nrow(m))
  if (!nrow(m)) return(NULL)
  m[, .(donor = es$donor[i], chrom1 = chr1, start1 = pos1 - 1L, end1 = pos1, chrom2 = chr2, start2 = pos2 - 1L,
        end2 = pos2, sv_id = paste0("esvee_", id), pe_support = 0L, strand1 = s1, strand2 = s2,
        svclass = cls(chr1, chr2, s1, s2), svmethod = "ESVEE")]
}))

## pcawg consensus (GRCh37 -> GRCh38)
pc <- man[format == "pcawg"]
dir.create("pcawg"); untar(a[3], files = unique(pc$key), exdir = "pcawg")
raw_pc <- rbindlist(lapply(seq_len(nrow(pc)), function(i) {
  b <- fread(cmd = paste("gzip -dc", shQuote(file.path("pcawg", pc$key[i]))),
             colClasses = list(character = c("chrom1", "chrom2", "strand1", "strand2")))
  audit[[paste(pc$donor[i], pc$key[i])]] <<- data.table(donor = pc$donor[i], format = "pcawg", records = nrow(b), junctions = NA_integer_)
  if (!nrow(b)) return(NULL)
  b[, .(donor = pc$donor[i], chr1 = nchr(chrom1), pos1 = as.integer(end1), s1 = strand1,
        chr2 = nchr(chrom2), pos2 = as.integer(end2), s2 = strand2, sv_id, svclass)]
}))
chain_txt <- file.path(tempdir(), "hg19ToHg38.over.chain")
system(paste("gzip -dc", shQuote(a[4]), ">", shQuote(chain_txt)))
chain <- import.chain(chain_txt)
lift <- function(chr, pos) {
  n <- length(chr); out <- data.table(chr = rep(NA_character_, n), pos = rep(NA_integer_, n), flip = rep(NA, n))
  ok <- chr %in% chroms & !is.na(pos) & pos >= 1L
  lo <- liftOver(GRanges(paste0("chr", chr[ok]), IRanges(pos[ok], width = 1L), strand = "+"), chain)
  one <- lengths(lo) == 1L
  lu <- unlist(lo[one]); idx <- which(ok)[one]
  out[idx, `:=`(chr = nchr(seqnames(lu)), pos = start(lu), flip = as.character(strand(lu)) == "-")]
  out
}
e1 <- lift(raw_pc$chr1, raw_pc$pos1); e2 <- lift(raw_pc$chr2, raw_pc$pos2)
flipo <- function(s, f) fifelse(f, fifelse(s == "+", "-", "+"), s)
lp <- raw_pc[, .(donor, chr1 = e1$chr, pos1 = e1$pos, s1 = flipo(s1, e1$flip),
                 chr2 = e2$chr, pos2 = e2$pos, s2 = flipo(s2, e2$flip), sv_id, svclass)]
n_pc <- nrow(lp)
lp <- lp[!is.na(chr1) & !is.na(chr2) & chr1 %in% chroms & chr2 %in% chroms]
sw <- cidx(lp$chr1) > cidx(lp$chr2) | (lp$chr1 == lp$chr2 & lp$pos1 > lp$pos2)
lp[sw, `:=`(chr1 = chr2, pos1 = pos2, s1 = s2, chr2 = chr1, pos2 = pos1, s2 = s1)]
lp[chr1 != chr2, svclass := "TRA"]
bed_pc <- lp[, .(donor, chrom1 = chr1, start1 = pos1 - 1L, end1 = pos1, chrom2 = chr2, start2 = pos2 - 1L, end2 = pos2,
                 sv_id = paste0("pcawg_", sv_id), pe_support = 0L, strand1 = s1, strand2 = s2, svclass,
                 svmethod = "PCAWG_consensus")]

bed <- rbind(bed_es, bed_pc)
bed <- unique(bed, by = c("donor", "chrom1", "end1", "chrom2", "end2", "strand1", "strand2"))
donors <- unique(man$donor)
for (d in donors) {
  x <- bed[donor == d][, donor := NULL]
  fwrite(x, file.path("bedpe", paste0(d, ".bedpe")), sep = "\t")
}
S <- merge(data.table(donor = donors), bed[, .(junctions = .N, DEL = sum(svclass == "DEL"), DUP = sum(svclass == "DUP"),
                                               INV = sum(grepl("INV", svclass)), TRA = sum(svclass == "TRA")), by = donor],
           by = "donor", all.x = TRUE)
S <- merge(unique(man[, .(donor, source, format)]), S, by = "donor")
fwrite(S, "bedpe_donor_summary.tsv", sep = "\t")
fwrite(data.table(item = c("donors", "esvee_junctions", "pcawg_junctions_raw", "pcawg_junctions_lifted", "junctions_final"),
                  value = c(length(donors), nrow(bed_es), n_pc, nrow(bed_pc), nrow(bed))), "bedpe_summary.tsv", sep = "\t")
print(S[, .(donors = .N, median = as.numeric(median(junctions, na.rm = TRUE)), zero = sum(is.na(junctions))), by = .(source, format)])
