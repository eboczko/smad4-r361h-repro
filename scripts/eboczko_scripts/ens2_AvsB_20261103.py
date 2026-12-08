#!/usr/bin/env python3
"""ens2_126: Ro(R31) SMAD4-B vs SMAD3-A engagement, bridge persistence, B-aligned displacement."""
import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis import align
from MDAnalysis.lib.distances import capped_distance
PREP='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/lesion_ens_screen_20261026/ens2_126000ns_m1/prep'
TOP=PREP+'/md_20ns_ext80000.tpr'; TRAJ=PREP+'/md_20ns.xtc'
OUT='/home/rad/Desktop/claude_out/ens2_AvsB_20261103.txt'
CUT=4.5; WIN=10000.0
u=mda.Universe(TOP,TRAJ)
ref=mda.Universe(TOP,TRAJ); ref.trajectory[0]
Bca='segid seg_1_Protein_chain_B and name CA'
lig=u.select_atoms('resname R31 and not name H*')
A=u.select_atoms('segid seg_0_Protein_chain_A and not name H*')
B=u.select_atoms('segid seg_1_Protein_chain_B and not name H*')
C=u.select_atoms('segid seg_2_Protein_chain_C and not name H*')
def nres(sel,box):
    p=capped_distance(lig.positions,sel.positions,CUT,box=box,return_distances=False)
    return len(np.unique(sel.resids[p[:,1]])) if len(p) else 0
T=[];NA=[];NB=[];NC=[];D=[];reflig=None
for ts in u.trajectory:
    box=ts.dimensions
    nA=nres(A,box);nB=nres(B,box);nC=nres(C,box)
    align.alignto(u,ref,select=Bca)
    com=lig.center_of_mass()
    if reflig is None: reflig=com
    T.append(ts.time);NA.append(nA);NB.append(nB);NC.append(nC);D.append(float(np.linalg.norm(com-reflig)))
T=np.array(T);NA=np.array(NA);NB=np.array(NB);NC=np.array(NC);D=np.array(D)
bridge=((NA>=1)&(NB>=1))
with open(OUT,'w') as f:
    f.write('ens2_126 Ro(R31) chain engagement | %.0f-%.0f ps, %d frames\n'%(T[0],T[-1],len(T)))
    f.write('window | mean distinct residues: B / A / C | bridge%% (both A&B) | B-aligned R31 disp\n')
    for a in np.arange(T[0],T[-1]+1,WIN):
        m=(T>=a)&(T<a+WIN)
        if not m.any(): continue
        f.write('  %5.0f-%5.0f ns | B %4.1f  A %4.1f  C %4.1f | bridge %3.0f%% | disp %4.1f A\n'%(
            a/1000,(a+WIN)/1000,NB[m].mean(),NA[m].mean(),NC[m].mean(),100*bridge[m].mean(),D[m].mean()))
    f.write('\noverall: B %.1f  A %.1f  C %.1f | bridge %.0f%% frames | max B-aligned disp %.1f A\n'%(
        NB.mean(),NA.mean(),NC.mean(),100*bridge.mean(),D.max()))
print('wrote',OUT)
