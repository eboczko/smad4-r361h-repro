#!/bin/bash
PY=/home/rad/miniconda3/envs/md_tools/bin/python3
SCR=/home/rad/Desktop/eboczko/scripts/lesion_bridge_persistence_20261026.py
GOSCR=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/lesion_ens_screen_Go_20261026
for d in "$GOSCR"/ens*/; do
  pose=$(basename "$d")
  echo "=========== $pose  lig=GOP ==========="
  "$PY" -u "$SCR" --prep "${d}prep" --lig GOP --out "$HOME/Desktop/claude_out/go_bridge/$pose" || echo "FAILED $pose"
done
echo ALLDONE
