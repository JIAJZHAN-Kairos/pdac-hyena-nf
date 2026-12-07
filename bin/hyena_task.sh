#!/usr/bin/env bash
# One HYENA regression task: chunk 0 = observed expression, chunk k >= 1 = permutations
# (k-1)*size+1 .. k*size, each run for the same number of PCs. Permutation j is drawn with seed j
# (pmt_seeded.R), so every PC setting sees the same permuted data, as in HYENA's example.sh.
# SV frequency cutoff (%) from $HYENA_F (default 5, as published).
# Usage: hyena_task.sh <hyena_R_dir> <setup_dir> <inputs_dir> <npc> <chunk> <size> <n_perm> <perm_mode> <flags...>
set -euo pipefail
H=$1; S=$2; IN=$3; NPC=$4; CH=$5; SIZE=$6; NPERM=$7; MODE=$8; shift 8
FLAGS="$*"
COMMON="-s $S/intermediate/DAT.sv_mapped_filtered_numSV.txt -i $IN/sample_ids.txt -a $S/tss_windows.txt \
  -p $IN/purity.txt -c $IN/cna.txt -m $IN/clindat.txt $FLAGS -f ${HYENA_F:-5} -C 10 --PC -n $NPC"
mkdir -p out
if [ "$CH" -eq 0 ]; then
  Rscript $H/HYENA.R -e $S/intermediate/DAT.exp.Rdata $COMMON -d out/ -w work/ > hyena_obs.log 2>&1
  ls out/*_posEstimate.txt
else
  : > null_pvalues.txt
  first=$(( (CH - 1) * SIZE + 1 )); last=$(( CH * SIZE )); [ $last -gt $NPERM ] && last=$NPERM
  for j in $(seq $first $last); do
    Rscript $(dirname $0)/pmt_seeded.R $S/intermediate/DAT.exp.Rdata pmt.Rdata $j $MODE $IN/batch.txt
    Rscript $H/HYENA.R -e pmt.Rdata $COMMON -d pmt_out/ -w pmt_work/ -x PMT$j --pmt > pmt_$j.log 2>&1
    f=$(ls pmt_out/PMT${j}.annot_sv*_posEstimate.txt)
    awk -F'\t' -v j=$j 'NR==1{for(i=1;i<=NF;i++) if($i=="pvalue") c=i; next} {print $c"\t"j}' "$f" >> null_pvalues.txt
    rm -rf pmt_out pmt_work pmt.Rdata
  done
  tail -n 3 pmt_$last.log
fi
