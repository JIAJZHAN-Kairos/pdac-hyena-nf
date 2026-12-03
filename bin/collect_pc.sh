#!/usr/bin/env bash
# Pool the permuted P values of one PC setting and compute empirical P / FDR with HYENA's empiricalp.R.
# Usage: collect_pc.sh <hyena_R_dir> <obs_dir> <npc> <null files...>
set -euo pipefail
H=$1; OBS=$2; NPC=$3; shift 3
cat "$@" | cut -f1 > pvalpmt.txt
cut -f2 "$@" | sort -u | wc -l > n_perm_used.txt
obs=$(ls $OBS/*_posEstimate.txt)
mkdir -p results
Rscript $H/empiricalp.R -o $obs -p pvalpmt.txt -d results/ > empiricalp.log 2>&1
ls results/*_adj.txt
gzip -c pvalpmt.txt > pvalpmt_PC${NPC}.txt.gz
