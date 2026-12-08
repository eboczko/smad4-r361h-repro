#!/bin/bash
source /home/rad/miniconda3/etc/profile.d/conda.sh && conda activate md_tools
B=/home/rad/Desktop/claude_out
CB=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds
APO=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep
SCR=/home/rad/Desktop/eboczko/scripts/score_pair_win_20261027.py
PY=/home/rad/miniconda3/envs/md_tools/bin/python3
nb(){ ls -dt $CB/$1_S2_142_*/prep | head -1; }
declare -A NL=( [ENT]=75 [LAR]=53 [REV]=87 [IMT]=68 )
L=$B/energy_bins_short.log; :>$L
MAXJ=3; sem(){ while [ $(jobs -rp|wc -l) -ge $MAXJ ]; do sleep 15; done; }
for K in ENT LAR REV IMT; do for b in 0 10000 20000 30000 40000; do
  e=$((b+10000)); lab=${K}_$((b/1000))_$((e/1000))
  sem
  ( $PY $SCR --holo-prep $(nb $K) --apo-prep $APO --lig $K --nlig ${NL[$K]} \
      --holo-traj-base md_50ns --apo-traj-base md_100ns --win-b $b --win-e $e --dt 100 \
      --label $lab --out $B/ebins_short/$K/$lab >>$L 2>&1 ) &
done; done
wait; echo "ENERGY BINS SHORT DONE $(date)" >>$L
