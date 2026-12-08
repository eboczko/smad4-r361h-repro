#!/bin/bash
O=/home/rad/Desktop/eboczko/pocket_analysis_20261109; cd $O
G=/usr/local/gromacs2025.4/bin/gmx
source /home/rad/miniconda3/etc/profile.d/conda.sh && conda activate md_tools
echo "[a] 142ns frame from fitted traj"
printf "0\n" | $G trjconv -s apo_ref.gro -f apo_fit.xtc -dump 142000 -o apo_f142.pdb >dump142.log 2>&1
echo "[b] fpocket on it"
conda run -n pocket_tools fpocket -f apo_f142.pdb >fpocket.log 2>&1
echo "[c] pick S2 pocket nearest C-His399"
python3 - << 'PY'
import glob, numpy as np, MDAnalysis as mda, shutil, warnings
warnings.filterwarnings('ignore')
O="/home/rad/Desktop/eboczko/pocket_analysis_20261109"
ref=mda.Universe(O+"/apo_f142.pdb")
h=ref.select_atoms("chainID C and resid 399 and name CA")
if not len(h): h=ref.select_atoms("segid C and resid 399 and name CA")
if not len(h): h=ref.select_atoms("resid 399 and name CA")
hc=h.positions.mean(0); print("His399 anchor n=%d"%len(h),hc)
best=None
for pa in sorted(glob.glob(O+"/apo_f142_out/pockets/pocket*_atm.pdb")):
    u=mda.Universe(pa); cen=u.atoms.center_of_geometry(); d=float(np.linalg.norm(cen-hc))
    print("  %-22s dist=%.1f  natoms=%d"%(pa.split('/')[-1],d,u.atoms.n_atoms))
    if best is None or d<best[1]: best=(pa,d)
print("S2 pocket =",best[0].split('/')[-1],"dist=%.1f"%best[1])
shutil.copy(best[0], O+"/s2_pocket.pdb")
PY
echo "[d] mdpocket across 200ns"
conda run -n pocket_tools mdpocket --trajectory_file apo_fit.xtc --trajectory_format xtc -f apo_ref.pdb --selected_pocket s2_pocket.pdb >mdpocket2.log 2>&1
echo "DONE"; head -2 mdpout_descriptors.txt 2>/dev/null; wc -l mdpout_descriptors.txt 2>/dev/null
