#!/usr/bin/env python3
"""WT vs R361H PAIRWISE interface contacts: B(SMAD4) residue <-> AC(SMAD3) residue pairs.
A pair is 'in contact' in a frame if any B-residue heavy atom is within CUT A of any AC-residue
heavy atom. Pair frequency = fraction of 801 frames in contact. Reports native WT pairs LOST in
mut (and pairs GAINED), on the same B_vs_AC partition as the +33.5 kcal/mol energy damage.
Topology _GMXMMPBSA_COM.pdb (author numbering, segids A/B/C); traj COM_traj_0.xtc (20-100 ns).

  /home/rad/miniconda3/envs/md_tools/bin/python3 interface_pairs_wtmut_20261102.py [--cut 4.5]
"""
import argparse, numpy as np
from pathlib import Path
from collections import defaultdict
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance

ROOT=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/05_analysis/mmpbsa_gb_pairwise_20_100ns')
SYS=[('WT',ROOT/'03_wt'),('MUT',ROOT/'04_R361H')]
TOP='_GMXMMPBSA_COM.pdb'; XTC='COM_traj_0.xtc'
OUT=Path('/home/rad/Desktop/claude_out/wtmut_pairs_20261102.txt')
B_SEL='segid B and not name H*'; AC_SEL='(segid A or segid C) and not name H*'

def reslabels(ag):
    # per-atom residue-serial index + a label per residue-serial
    labs=[]; idx=np.empty(ag.n_atoms,int); seen={}
    for k,a in enumerate(ag):
        key=(a.segid,a.resid,a.resname)
        if key not in seen:
            seen[key]=len(labs); labs.append('%s%d/%s'%(a.resname,a.resid,a.segid))
        idx[k]=seen[key]
    return idx, labs

def analyze(dpath, cut):
    u=mda.Universe(str(Path(dpath)/TOP), str(Path(dpath)/XTC))
    B=u.select_atoms(B_SEL); AC=u.select_atoms(AC_SEL)
    bidx,blab=reslabels(B); aidx,alab=reslabels(AC)
    cnt=defaultdict(int); nfr=0
    for ts in u.trajectory:
        p=capped_distance(B.positions, AC.positions, cut, box=ts.dimensions, return_distances=False)
        nfr+=1
        if len(p)==0: continue
        rp=np.stack([bidx[p[:,0]], aidx[p[:,1]]],axis=1)
        for bi,ai in map(tuple,np.unique(rp,axis=0)):
            cnt[(blab[bi],alab[ai])]+=1
    return nfr,{k:v/nfr for k,v in cnt.items()}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--cut',type=float,default=4.5); a=ap.parse_args()
    OUT.parent.mkdir(parents=True,exist_ok=True)
    (wn,wf)=analyze(SYS[0][1],a.cut); (mn,mf)=analyze(SYS[1][1],a.cut)
    allk=set(wf)|set(mf)
    print('pairs with contact freq>0: WT %d, mut %d, union %d (frames: WT %d, mut %d)'%(
        len(wf),len(mf),len(allk),wn,mn))
    lost=sorted(allk,key=lambda k:(mf.get(k,0)-wf.get(k,0)))      # most negative first
    gain=sorted(allk,key=lambda k:-(mf.get(k,0)-wf.get(k,0)))
    def block(title,keys,f,cond,topn=40):
        f.write('\n%s\n  %-14s %-14s %7s %7s %8s\n'%(title,'SMAD4-B','SMAD3-AC','WT','mut','delta'))
        n=0
        for k in keys:
            w=wf.get(k,0); m=mf.get(k,0); d=m-w
            if not cond(w,m,d): continue
            f.write('  %-14s %-14s %7.2f %7.2f %+8.2f\n'%(k[0],k[1],w,m,d)); n+=1
            if n>=topn: break
        return n
    with open(OUT,'w') as f:
        f.write('WT vs R361H PAIRWISE interface contacts  B(SMAD4)<->AC(SMAD3)  cut=%.1f A\n'%a.cut)
        f.write('traj COM_traj_0.xtc 20-100 ns (%d frames); pair freq = fraction of frames in contact\n'%wn)
        nL=block('NATIVE PAIRS LOST IN MUT (WT>=0.30, lost >=0.30)',lost,f,
                 lambda w,m,d: w>=0.30 and d<=-0.30, topn=60)
        nG=block('PAIRS GAINED IN MUT (mut>=0.30, gained >=0.30)',gain,f,
                 lambda w,m,d: m>=0.30 and d>=0.30, topn=60)
        f.write('\nnative pairs lost (WT>=0.30, -0.30): %d\n'%nL)
        f.write('pairs gained (mut>=0.30, +0.30): %d\n'%nG)
        # Asp408/A partners, both systems
        f.write('\nAsp408/A (SMAD3) partners on SMAD4-B:\n')
        for lab,dd in [('WT',wf),('mut',mf)]:
            ps=sorted([(k[0],v) for k,v in dd.items() if k[1]=='ASP408/A'],key=lambda x:-x[1])[:6]
            f.write('  %-4s %s\n'%(lab,', '.join('%s %.2f'%(b,v) for b,v in ps)))
    print('\n--- top 15 native B<->AC pairs LOST in R361H ---')
    print('  %-13s %-13s %6s %6s %7s'%('SMAD4-B','SMAD3-AC','WT','mut','delta'))
    n=0
    for k in lost:
        w=wf.get(k,0); m=mf.get(k,0); d=m-w
        if w<0.30 or d>-0.30: continue
        print('  %-13s %-13s %6.2f %6.2f %+7.2f'%(k[0],k[1],w,m,d)); n+=1
        if n>=15: break
    print('\nfull table -> %s'%OUT)

if __name__=='__main__': main()
