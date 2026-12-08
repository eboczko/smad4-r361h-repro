#!/usr/bin/env python3
"""SMAD3 A<->C (intra-SMAD3) interface residue-pair contacts: WT/mut damage + Ro@S2 apo/holo.
Partition = chain A vs chain C. WT/mut from COM pdb (author, 20-100ns); Ro S2 apo/holo from raw md
(sequential->author A+227/C-202; 100-200ns converged). cut 4.5 A, min-image."""
import numpy as np
from pathlib import Path
from collections import defaultdict
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance
L='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300'
MM=L+'/05_analysis/mmpbsa_gb_pairwise_20_100ns'; LMD=L+'/07_ligand_md'
CUT=4.5; OUT=Path('/home/rad/Desktop/claude_out/wtmut_AC_pairs_20261102.txt')
S2A=LMD+'/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep'
S2H=LMD+'/campaign_builds/Ro_S2_142_20261021_174412/prep'
SYS=[('WT',MM+'/03_wt/_GMXMMPBSA_COM.pdb',MM+'/03_wt/COM_traj_0.xtc','pdb',None,None,1),
     ('mut',MM+'/04_R361H/_GMXMMPBSA_COM.pdb',MM+'/04_R361H/COM_traj_0.xtc','pdb',None,None,1),
     ('S2apo',S2A+'/md_100ns.tpr',S2A+'/md_100ns.xtc','tpr',100000,200000,5),
     ('S2holo',S2H+'/md_100ns.tpr',S2H+'/md_100ns.xtc','tpr',100000,200000,5)]
OFFS={'A':227,'C':-202}
def build(u,seq):
    segs=[s for s in u.segments if len(s.residues)>30][:3]
    A=segs[0].atoms.select_atoms('not name H*'); C=segs[2].atoms.select_atoms('not name H*')
    oa=OFFS['A'] if seq else 0; oc=OFFS['C'] if seq else 0
    Alab=np.array(['A%d'%(r+oa) for r in A.resids]); Clab=np.array(['C%d'%(r+oc) for r in C.resids])
    nm={}
    for a in A: nm['A%d'%(a.resid+oa)]=a.resname
    for a in C: nm['C%d'%(a.resid+oc)]=a.resname
    return A,Alab,C,Clab,nm
def run(label,topo,traj,kind,tb,te,st):
    u=mda.Universe(topo,traj); A,Alab,C,Clab,nm=build(u,kind=='tpr')
    cnt=defaultdict(int); nfr=0
    for ts in u.trajectory[::st]:
        if tb is not None and ts.time<tb: continue
        if te is not None and ts.time>te: break
        box=ts.dimensions if (kind=='tpr' and np.all(ts.dimensions[:3]>1)) else None
        p=capped_distance(A.positions,C.positions,CUT,box=box,return_distances=False)
        nfr+=1
        if len(p)==0: continue
        for a,c in np.unique(np.stack([Alab[p[:,0]],Clab[p[:,1]]],1),axis=0): cnt[(a,c)]+=1
    return {k:v/nfr for k,v in cnt.items()},nm,nfr
def main():
    OUT.parent.mkdir(parents=True,exist_ok=True); R={}; NAME={}
    for s in SYS:
        f,nm,nfr=run(*s); R[s[0]]=f; NAME.update(nm)
        print('[%s] frames=%d  A<->C pairs>0 = %d'%(s[0],nfr,len(f)))
    wt,mu,sa,sh=R['WT'],R['mut'],R['S2apo'],R['S2holo']; tot=lambda d:sum(d.values())
    def disp(k): b,a=k; return '%s%s/%s'%(NAME.get(b,'?'),b[1:],b[0]),'%s%s/%s'%(NAME.get(a,'?'),a[1:],a[0])
    lost=sorted((k for k in wt if wt[k]>=0.30 and wt[k]-mu.get(k,0)>=0.30),key=lambda k:-(wt[k]-mu.get(k,0)))
    with open(OUT,'w') as fo:
        fo.write('SMAD3 A<->C interface  cut %.1f\nmean A<->C pair-contacts: WT %.1f mut %.1f S2apo %.1f S2holo %.1f\n'%(CUT,tot(wt),tot(mu),tot(sa),tot(sh)))
        fo.write('\nNATIVE A<->C PAIRS LOST IN MUT (WT mut S2apo S2holo)\n  %-13s %-13s %6s %6s %6s %6s\n'%('SMAD3-A','SMAD3-C','WT','mut','apo','holo'))
        for k in lost:
            bD,aD=disp(k); fo.write('  %-13s %-13s %6.2f %6.2f %6.2f %6.2f\n'%(bD,aD,wt[k],mu.get(k,0),sa.get(k,0),sh.get(k,0)))
        res=[k for k in lost if sh.get(k,0)>=0.30 and sh.get(k,0)-sa.get(k,0)>=0.20]
        fo.write('\nnative A<->C lost: %d ; Ro@S2 re-formed: %d\n'%(len(lost),len(res)))
    print('\nmean A<->C pair-contacts: WT %.1f  mut %.1f (%+.1f) | S2apo %.1f  S2holo %.1f'%(tot(wt),tot(mu),tot(mu)-tot(wt),tot(sa),tot(sh)))
    print('\nNATIVE A<->C PAIRS LOST IN MUT (top 20):\n  %-12s %-12s %5s %5s %5s %5s'%('SMAD3-A','SMAD3-C','WT','mut','apo','holo'))
    for k in lost[:20]:
        bD,aD=disp(k); print('  %-12s %-12s %5.2f %5.2f %5.2f %5.2f'%(bD,aD,wt[k],mu.get(k,0),sa.get(k,0),sh.get(k,0)))
    print('\nnative A<->C lost: %d ; Ro@S2 re-formed: %d\nfull -> %s'%(len(lost),len([k for k in lost if sh.get(k,0)>=0.3 and sh.get(k,0)-sa.get(k,0)>=0.2]),OUT))
if __name__=='__main__': main()
