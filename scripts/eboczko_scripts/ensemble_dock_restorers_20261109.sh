#!/bin/bash
GMX=/usr/local/gromacs2025.4/bin/gmx
source /home/rad/miniforge3/etc/profile.d/conda.sh && conda activate vina
O=/home/rad/Desktop/eboczko/ensemble_dock_20261109
PA=/home/rad/Desktop/eboczko/pocket_analysis_20261109
SIZE=22.0; EXH=16; SEED=202611021
declare -A LIG=(
 [NIL]=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/06_docking/s2_focused_redock_20261102/poses/CHEMBL255863_p001_s001.pdbqt
 [ZAV]=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/fda_cgenff_20261103/zavegepant_plus1.pdbqt
 [SOR]=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/fda_cgenff_20261105/sorafenib/sorafenib.pdbqt
 [BIL]=/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/fda_cgenff_20261105/bilastine/bilastine.pdbqt )
echo 0 | $GMX trjconv -f $PA/apo_fit.xtc -s $PA/apo_ref.pdb -skip 100 -sep -o $O/frames/f.pdb >/dev/null 2>&1
box_center(){ python3 - "$1" <<'PY'
import sys
xs=ys=zs=n=0.0
want={'263','265','273','274','234','249','399','401'}
for L in open(sys.argv[1]):
    if L[:4]=='ATOM' and L[12:16].strip()=='CA' and L[22:26].strip() in want:
        xs+=float(L[30:38]); ys+=float(L[38:46]); zs+=float(L[46:54]); n+=1
print(f"{xs/n:.3f} {ys/n:.3f} {zs/n:.3f}")
PY
}
MAXJ=4; sem(){ while [ $(jobs -rp|wc -l) -ge $MAXJ ]; do sleep 5; done; }
:> $O/results.tsv
for fp in $O/frames/f[0-9]*.pdb; do
  fr=$(basename $fp .pdb); rec=$O/rec/$fr.pdbqt
  [ -s "$rec" ] || obabel $fp -O $rec -xr >/dev/null 2>&1
  read cx cy cz < <(box_center $fp)
  for K in NIL ZAV SOR BIL; do
    sem
    ( vina --receptor $rec --ligand ${LIG[$K]} \
        --center_x $cx --center_y $cy --center_z $cz \
        --size_x $SIZE --size_y $SIZE --size_z $SIZE \
        --exhaustiveness $EXH --seed $SEED --cpu 4 --out $O/dock/${K}_${fr}.pdbqt \
        > $O/dock/${K}_${fr}.log 2>&1
      sc=$(awk 'NF>=2 && $1=="1" && $2 ~ /^-?[0-9]/{print $2; exit}' $O/dock/${K}_${fr}.log)
      echo -e "${K}\t${fr}\t${sc}" >> $O/results.tsv ) &
  done
done
wait
python3 - <<'PY'
import collections, statistics as st
d=collections.defaultdict(list)
for L in open("/home/rad/Desktop/eboczko/ensemble_dock_20261109/results.tsv"):
    p=L.rstrip("\n").split("\t")
    if len(p)>=3 and p[2]:
        try: d[p[0]].append(float(p[2]))
        except: pass
ref={'NIL':-10.44,'ZAV':-11.25,'SOR':-9.16,'BIL':-8.24}
print(f"{'lig':4s}{'n':>4s}{'single160':>11s}{'ens_best':>10s}{'ens_mean':>10s}{'ens_med':>9s}")
for k in ['NIL','ZAV','SOR','BIL']:
    v=sorted(d[k])
    if v: print(f"{k:4s}{len(v):4d}{ref[k]:11.2f}{v[0]:10.2f}{st.mean(v):10.2f}{st.median(v):9.2f}")
    else: print(f"{k:4s}  no data")
print("ENSEMBLE DOCK DONE")
PY
