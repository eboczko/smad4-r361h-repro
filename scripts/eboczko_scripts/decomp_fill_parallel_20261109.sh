#!/bin/bash
source /home/rad/miniconda3/etc/profile.d/conda.sh && conda activate md_tools
B=/home/rad/Desktop/claude_out
CB=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds
APO=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep
SCR=/home/rad/Desktop/eboczko/scripts/score_pair_win_20261027.py
DEC=/home/rad/Desktop/eboczko/scripts/decomp_pair_20261105.py
PY=/home/rad/miniconda3/envs/md_tools/bin/python3
L=$B/decomp_fill_parallel.log; : > $L
nb(){ ls -dt $CB/$1_S2_142_*/prep | head -1; }
MAXJ=3
sem(){ while [ $(jobs -rp | wc -l) -ge $MAXJ ]; do sleep 20; done; }
run(){ echo "[start $(date +%T)] $1" >>$L; $PY $DEC "$1" >>$L 2>&1; echo "[done  $(date +%T)] $1" >>$L; }
scdec(){ echo "[score $(date +%T)] $1 50-100" >>$L
  $PY $SCR --holo-prep $(nb $1) --apo-prep $APO --lig $1 --nlig $2 --holo-traj-base md_50ns --apo-traj-base md_100ns \
     --win-b 50000 --win-e 100000 --dt 100 --label $1_S2_142_ext100 --out $B/fda_$1_S2_142_ext100 >>$L 2>&1
  $PY $DEC ${1}_holo_50100=$B/fda_$1_S2_142_ext100/holo/full_protein_B_vs_AC >>$L 2>&1
  echo "[done  $(date +%T)] $1 50-100" >>$L; }
sem; run ZAV_holo_2050=$B/fda_ZAV_S2_142/holo/full_protein_B_vs_AC &
sem; run SOR_holo_2050=$B/fda_SOR_S2_142/holo/full_protein_B_vs_AC &
sem; run SOR_holo_100200=$B/fda_SOR_S2_142_ext200/holo/full_protein_B_vs_AC &
sem; run BIL_holo_2050=$B/fda_BIL_S2_142/holo/full_protein_B_vs_AC &
sem; run BIL_holo_100200=$B/fda_BIL_S2_142_ext200/holo/full_protein_B_vs_AC &
sem; scdec SOR 48 &
sem; scdec BIL 71 &
wait; echo "ALL DECOMP FILL DONE $(date)" >>$L
