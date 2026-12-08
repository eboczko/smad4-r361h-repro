#!/usr/bin/env python3
"""Where does Ro (R31) sit across the ens2_126 trajectory, and when does it leave the lesion pocket?"""
import numpy as np
from collections import defaultdict
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance

PREP='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/lesion_ens_screen_20261026/ens2_126000ns_m1/prep'
TOP=PREP+'/md_20ns_ext80000.tpr'; TRAJ=PREP+'/md_20ns.xtc'
OUT='/home/rad/Desktop/claude_out/ens2_relocation_20261103.txt'
CUT=4.5; WIN=10000.0  # ps/window
EXCL='R31 TIP3 TIP3P SOL WAT SOD CLA POT NA CL K SPCE'
def author(s):
    return 'A%d'%(s+227) if s<=198 else ('B%d'%(s+115) if s<=431 else 'C%d'%(s-202))
u=mda.Universe(TOP,TRAJ)
lig=u.select_atoms('resname R31 and not name H*')
prot=u.select_atoms('not (resname %s) and not name H*'%EXCL)
assert len(lig)>0,'no R31'
plab=np.array([author(r) for r in prot.resids])
T=[];CON=[];COM=[]
for ts in u.trajectory:
    p=capped_distance(lig.positions,prot.positions,CUT,box=ts.dimensions,return_distances=False)
    CON.append(set(plab[p[:,1]]) if len(p) else set()); COM.append(lig.center_of_mass()); T.append(ts.time)
T=np.array(T);COM=np.array(COM)
ref=COM[T<T[0]+WIN].mean(0); disp=np.linalg.norm(COM-ref,axis=1)
def topset(mask,thr=0.3):
    c=defaultdict(int);n=max(mask.sum(),1)
    for i in np.where(mask)[0]:
        for r in CON[i]: c[r]+=1
    return {k for k,v in c.items() if v/n>=thr}
with open(OUT,'w') as f:
    f.write('ens2_126 R31 relocation | %.0f-%.0f ps, %d frames | prot resid %d-%d, segs %s\n'%(
        T[0],T[-1],len(T),prot.resids.min(),prot.resids.max(),list(dict.fromkeys(prot.segids))))
    for a in np.arange(T[0],T[-1]+1,WIN):
        m=(T>=a)&(T<a+WIN)
        if not m.any(): continue
        c=defaultdict(int);n=m.sum()
        for i in np.where(m)[0]:
            for r in CON[i]: c[r]+=1
        top=', '.join('%s:%.2f'%(k,v/n) for k,v in sorted(c.items(),key=lambda x:-x[1])[:8])
        f.write('  %5.0f-%5.0f ns | disp %4.1f A | %s\n'%(a/1000,(a+WIN)/1000,disp[m].mean(),top))
    es=topset(T<T[0]+WIN); ls=topset(T>=T[-1]-WIN)
    f.write('\nEarly pocket (first %.0fns): %s\nLate pocket (last %.0fns): %s\n'%(WIN/1000,sorted(es),WIN/1000,sorted(ls)))
    f.write('KEPT: %s\nLOST (left behind): %s\nGAINED (moved to): %s\n'%(sorted(es&ls),sorted(es-ls),sorted(ls-es)))
print('wrote',OUT)
