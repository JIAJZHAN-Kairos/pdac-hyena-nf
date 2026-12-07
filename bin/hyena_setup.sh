#!/usr/bin/env bash
# HYENA steps before regression, with the original scripts (yanglab-computationalgenomics/HYENA 638abc7):
#   calc_wind.R (TSS +/- 500 kb) -> mapsv.R -> quantNorm.R -> normal_score.R
# mapsv.R is run once per chromosome of the TSS windows (every BEDPE each time) and the per-chromosome
# outputs are stacked. mapsv.R only joins breakpoints to windows and collapses per gene, so the result is
# the same as one genome-wide call; the split avoids its quadratic loops over all SV-gene pairs.
# Usage: hyena_setup.sh <hyena_dir> <annot> <inputs_dir> <threads> [R subdir, default R] [extra mapsv.R args]
# Corrected arms: R_corr (random tie-breaking in normal_score.R) and "--del 1 --inv 1" (drop DEL and INV
# < 10 kb as HYENA already does for DUP, so that Esvee and PCAWG consensus calls are filtered alike).
set -euo pipefail
H0=$1; ANNOT=$2; IN=$3; T=${4:-4}; RD=${5:-R}; MX=${6:-}
H=$(mktemp -d); ln -s $H0/$RD $H/R
mkdir -p intermediate/mapsv_chr logs
Rscript $H/R/calc_wind.R -r $ANNOT -w tss_windows.txt > logs/calc_wind.log 2>&1 || { tail -n 30 logs/calc_wind.log >&2; exit 1; }
# one window file per chromosome that has breakpoints in at least one donor
awk -F'\t' 'FNR>1{print $1; print $4}' $IN/bedpe/*.bedpe | sort -u > bp_chroms.txt
head -1 tss_windows.txt > hdr.txt
cut -f1 tss_windows.txt | tail -n +2 | sort -u | grep -Fxf bp_chroms.txt > chroms.txt || true
while read c; do
  { cat hdr.txt; awk -F'\t' -v c="$c" 'NR>1 && $1==c' tss_windows.txt; } > intermediate/mapsv_chr/win_$c.txt
done < chroms.txt
# mapsv.R fails ("invalid argument to unary operator") when a chromosome has no SV-gene pair lying wholly
# inside a gene body (merged1[-remove, ] with remove = NULL); there is then nothing to remove, so the
# chromosome is rerun with --ingene 0, which gives the same pairs. Recorded in mapsv_ingene0.txt.
run_chr() {
  c=$1
  args="-r intermediate/mapsv_chr/win_$c.txt -i $IN/sample_ids.txt -b $IN/bedpe/ -w intermediate/mapsv_chr/out_$c/ -x C$c $MX"
  if ! Rscript $H/R/mapsv.R $args > logs/mapsv_$c.log 2>&1; then
    if grep -q "Removing gene body SVs" logs/mapsv_$c.log && grep -q "invalid argument to unary operator" logs/mapsv_$c.log; then
      echo "$c" >> mapsv_ingene0.txt
      Rscript $H/R/mapsv.R $args --ingene 0 > logs/mapsv_${c}_ingene0.log 2>&1 || echo "$c" >> mapsv_failed.txt
    else
      echo "$c" >> mapsv_failed.txt
    fi
  fi
}
export -f run_chr; export H IN MX
: > mapsv_failed.txt; : > mapsv_ingene0.txt
xargs -a chroms.txt -P $T -I{} bash -c 'run_chr {}'
Rscript $(dirname $0)/stack_mapsv.R chroms.txt mapsv_failed.txt $IN/sample_ids.txt intermediate/DAT.sv_mapped_filtered_numSV.txt
logrun() { local n=$1; shift; "$@" > logs/$n.log 2>&1 || { echo "== $n failed" >&2; tail -n 30 logs/$n.log >&2; exit 1; }; }
logrun quantNorm Rscript $H/R/quantNorm.R -e $IN/exp.txt -w intermediate/ -i $IN/sample_ids.txt
logrun normal_score Rscript $H/R/normal_score.R -e intermediate/DAT.exp_quant.txt -w intermediate/
cp mapsv_ingene0.txt logs/
test -s intermediate/DAT.exp.Rdata
