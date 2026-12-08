#!/bin/bash
set -e
G=/usr/local/gromacs2025.4/bin/gmx
AP=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep
B=/home/rad/Desktop/claude_out
O=/home/rad/Desktop/eboczko/pocket_analysis_20261109
mkdir -p $O; cd $O
echo "[1] frame-0 protein reference (whole)"
printf "Protein\n" | $G trjconv -s $AP/md_100ns.tpr -f $AP/md_100ns.xtc -dump 0 -pbc whole -o apo_ref.pdb >t1.log 2>&1
printf "Protein\n" | $G trjconv -s $AP/md_100ns.tpr -f $AP/md_100ns.xtc -dump 0 -pbc whole -o apo_ref.gro >>t1.log 2>&1
echo "[2] whole protein trajectory (skip 10 -> ~2000 frames)"
printf "Protein\n" | $G trjconv -s $AP/md_100ns.tpr -f $AP/md_100ns.xtc -pbc whole -skip 10 -o apo_whole.xtc >t2.log 2>&1
echo "[3] fit rot+trans"
printf "Backbone\nProtein\n" | $G trjconv -s apo_ref.gro -f apo_whole.xtc -fit rot+trans -o apo_fit.xtc >t3.log 2>&1
echo "[4] NIL pose -> pocket definition"
source /home/rad/miniconda3/etc/profile.d/conda.sh && conda activate md_tools
python3 -c "
import warnings; warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.analysis import align
ref=mda.Universe('apo_ref.pdb')
holo=mda.Universe('$B/fda_NIL_S2_142/holo/solute/reference.pdb')
align.alignto(holo, ref, select='name CA')
nil=holo.select_atoms('resname NIL')
nil.write('nil_pocket.pdb')
print('NIL pocket atoms:', nil.n_atoms)
"
echo "[5] mdpocket at the S2/NIL site"
conda run -n pocket_tools mdpocket --trajectory_file apo_fit.xtc --trajectory_format xtc -f apo_ref.pdb --selected_pocket nil_pocket.pdb >mdpocket.log 2>&1
echo "DONE -> $O/mdpout_descriptors.txt"; head -2 mdpout_descriptors.txt; wc -l mdpout_descriptors.txt
