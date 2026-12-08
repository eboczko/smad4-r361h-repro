#!/usr/bin/env bash
# Export a viewable trajectory (protein+ligand, PBC-clean, rotation/translation-fitted) + a chained
# reference PDB, for loading into PyMOL as states:  load ref.pdb ; load_traj traj.xtc
#
#   export_traj_20261024.sh <PREP_dir> <OUT_dir> [LIG=CAP] [DT_ps=200]
#   DT_ps=200 over a 100 ns run -> ~500 frames.
set -euo pipefail
GMX=/usr/local/gromacs2025.4/bin/gmx
PY=/home/rad/miniconda3/envs/md_tools/bin/python3
STAMP=/home/rad/Desktop/eboczko/scripts/stamp_chains_20261024.py
PREP="$1"; OUT="$2"; LIG="${3:-CAP}"; DT="${4:-200}"
mkdir -p "$OUT"; cd "$OUT"

echo "[1/4] pbc whole"
printf "0\n"    | "$GMX" trjconv -s "$PREP/md_100ns.tpr" -f "$PREP/md_100ns.xtc" -n "$PREP/groups.ndx" -pbc whole   -o _whole.xtc
echo "[2/4] pbc cluster (reassemble complex)"
printf "0\n0\n" | "$GMX" trjconv -s "$PREP/md_100ns.tpr" -f _whole.xtc           -n "$PREP/groups.ndx" -pbc cluster -o _clust.xtc
echo "[3/4] fit rot+trans + stride dt=${DT} ps"
printf "0\n0\n" | "$GMX" trjconv -s "$PREP/md_100ns.tpr" -f _clust.xtc           -n "$PREP/groups.ndx" -fit rot+trans -dt "$DT" -o cap_s1_traj.xtc
echo "[4/4] reference frame + chain stamp"
printf "0\n"    | "$GMX" trjconv -s "$PREP/md_100ns.tpr" -f cap_s1_traj.xtc      -n "$PREP/groups.ndx" -dump 0 -o _ref.pdb
"$PY" "$STAMP" --pdb _ref.pdb --prep "$PREP" --out cap_s1_ref_chains.pdb
rm -f _whole.xtc _clust.xtc _ref.pdb
echo "DONE -> $OUT/cap_s1_traj.xtc  +  $OUT/cap_s1_ref_chains.pdb"
