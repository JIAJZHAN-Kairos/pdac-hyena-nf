#!/usr/bin/env bash
# HYENA steps before regression, with the original scripts (yanglab-computationalgenomics/HYENA 638abc7):
#   calc_wind.R (TSS +/- 500 kb) -> mapsv.R -> quantNorm.R -> normal_score.R
# mapsv.R is run once per chromosome of the TSS windows (every BEDPE each time) and the per-chromosome
# outputs are stacked. mapsv.R only joins breakpoints to windows and collapses per gene, so the result is
# the same as one genome-wide call; the split avoids its quadratic loops over all SV-gene pairs.
# Usage: hyena_setup.sh <hyena_dir> <annot> <inputs_dir> <threads>
set -euo pipefail
H=$1; ANNOT=$2; IN=$3; T=${4:-4}
mkdir -p intermediate/mapsv_chr logs
Rscript $H/R/calc_wind.R -r $ANNOT -w tss_windows.txt > logs/calc_wind.log 2>&1
# one window file per chromosome that has breakpoints in at least one donor
awk -F'\t' 'FNR>1{print $1; print $4}' $IN/bedpe/*.bedpe | sort -u > bp_chroms.txt
head -1 tss_windows.txt > hdr.txt
cut -f1 tss_windows.txt | tail -n +2 | sort -u | grep -Fxf bp_chroms.txt > chroms.txt || true
while read c; do
  { cat hdr.txt; awk -F'\t' -v c="$c" 'NR>1 && $1==c' tss_windows.txt; } > intermediate/mapsv_chr/win_$c.txt
done < chroms.txt
run_chr() {
  c=$1
  Rscript $H/R/mapsv.R -r intermediate/mapsv_chr/win_$c.txt -i $IN/sample_ids.txt -b $IN/bedpe/ \
    -w intermediate/mapsv_chr/out_$c/ -x C$c > logs/mapsv_$c.log 2>&1 || echo "$c" >> mapsv_failed.txt
}
export -f run_chr; export H IN
: > mapsv_failed.txt
xargs -a chroms.txt -P $T -I{} bash -c 'run_chr {}'
Rscript $(dirname $0)/stack_mapsv.R chroms.txt mapsv_failed.txt $IN/sample_ids.txt intermediate/DAT.sv_mapped_filtered_numSV.txt
Rscript $H/R/quantNorm.R -e $IN/exp.txt -w intermediate/ -i $IN/sample_ids.txt > logs/quantNorm.log 2>&1
Rscript $H/R/normal_score.R -e intermediate/DAT.exp_quant.txt -w intermediate/ > logs/normal_score.log 2>&1
test -s intermediate/DAT.exp.Rdata
