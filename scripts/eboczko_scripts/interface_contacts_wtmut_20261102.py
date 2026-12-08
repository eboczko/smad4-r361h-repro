#!/usr/bin/env python3
"""WT vs R361H interface CONTACT comparison on the B(SMAD4) <-> AC(SMAD3) partition.

Topology: _GMXMMPBSA_COM.pdb  (author numbering; segids A/B/C; same COM gmx_MMPBSA scored)
Trajectory: COM_traj_0.xtc    (PBC-clean, complex-only, 20-100 ns, 801 frames)

For each system, per-residue interface contact frequency = fraction of frames in which that residue
has >=1 heavy-atom pair within CUT A of the OTHER partner's heavy atoms. Report WT, mut, and the
per-residue damage (mut - WT) on each side, plus mean interface heavy-atom contact pairs / frame.
This is the SAME B_vs_AC partition as the +33.5 kcal/mol energy damage, so the two are comparable.

  /home/rad/miniconda3/envs/md_tools/bin/python3 interface_contacts_wtmut_20261102.py [--cut 4.5]
"""
import argparse, numpy as np
from pathlib import Path
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance

ROOT=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/05_analysis/mmpbsa_gb_pairwise_20_100ns')
SYS=[('WT',ROOT/'03_wt'),('MUT',ROOT/'04_R361H')]
TOP='_GMXMMPBSA_COM.pdb'; XTC='COM_traj_0.xtc'
OUT=Path('/home/rad/Desktop/claude_out/wtmut_contacts_20261102.txt')
B_SEL='segid B and not name H*'
AC_SEL='(segid A or segid C) and not name H*'

def reskeys(ag):
    return np.array(['%s:%d:%s'%(s,r,n) for s,r,n in zip(ag.segids,ag.resids,ag.resnames)])

def analyze(dpath, cut):
    u=mda.Universe(str(Path(dpath)/TOP), str(Path(dpath)/XTC))
    B=u.select_atoms(B_SEL); AC=u.select_atoms(AC_SEL)
    bres=reskeys(B); ares=reskeys(AC)
    from collections import defaultdict
    bf=defaultdict(int); af=defaultdict(int); pairsum=0; nfr=0
    for ts in u.trajectory:
        p=capped_distance(B.positions, AC.positions, cut, box=ts.dimensions, return_distances=False)
        nfr+=1
        if len(p)==0: continue
        pairsum+=len(p)
        for k in np.unique(bres[p[:,0]]): bf[k]+=1
        for k in np.unique(ares[p[:,1]]): af[k]+=1
    return nfr, pairsum/nfr, {k:v/nfr for k,v in bf.items()}, {k:v/nfr for k,v in af.items()}

def fmtkey(k):
    s,r,n=k.split(':'); return '%s%s/%s'%(n,r,s)

def table(label, wt, mut, f, minfreq=0.05, topn=30):
    keys=sorted(set(wt)|set(mut), key=lambda k:-abs(mut.get(k,0)-wt.get(k,0)))
    f.write('\n%s  (contact freq: fraction of 801 frames; delta = mut - WT; -=lost in mut)\n'%label)
    f.write('  %-14s %7s %7s %8s\n'%('residue','WT','mut','delta'))
    shown=0
    for k in keys:
        w=wt.get(k,0.0); m=mut.get(k,0.0); d=m-w
        if max(w,m)<minfreq and abs(d)<minfreq: continue
        f.write('  %-14s %7.2f %7.2f %+8.2f\n'%(fmtkey(k),w,m,d))
        shown+=1
        if shown>=topn: break
    return keys

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--cut',type=float,default=4.5); a=ap.parse_args()
    OUT.parent.mkdir(parents=True,exist_ok=True)
    res={}
    for name,d in SYS:
        nfr,pmean,bf,af=analyze(d,a.cut)
        res[name]=(nfr,pmean,bf,af)
        print('[%s] frames=%d  mean interface heavy-atom contact pairs/frame = %.1f'%(name,nfr,pmean))
    (wn,wp,wbf,waf)=res['WT']; (mn,mp,mbf,maf)=res['MUT']
    with open(OUT,'w') as f:
        f.write('WT vs R361H interface contacts  B(SMAD4) <-> AC(SMAD3)   cut=%.1f A\n'%a.cut)
        f.write('traj: COM_traj_0.xtc (20-100 ns, %d frames); partition = MM/GBSA B_vs_AC\n'%wn)
        f.write('\nmean interface heavy-atom contact pairs / frame:  WT %.1f   mut %.1f   (%+.1f, %.0f%%)\n'%(
            wp,mp,mp-wp,100*(mp-wp)/wp))
        bk=table('SMAD4 (seg B) interface residues', wbf, mbf, f)
        ak=table('SMAD3 (seg A+C) interface residues', waf, maf, f)
        f.write('\nlesion partners:\n')
        for tag,dw,dm in [('361/B',wbf,mbf),('408',waf,maf)]:
            for k in sorted(set(dw)|set(dm)):
                _,r,_=k.split(':')
                if (tag=='361/B' and r=='361') or (tag=='408' and r=='408'):
                    f.write('  %-14s WT %.2f  mut %.2f  (%+.2f)\n'%(fmtkey(k),dw.get(k,0),dm.get(k,0),dm.get(k,0)-dw.get(k,0)))
        def lost(d_w,d_m,th=0.20):
            return sum(1 for k in set(d_w)|set(d_m) if d_m.get(k,0)-d_w.get(k,0)<=-th)
        def gain(d_w,d_m,th=0.20):
            return sum(1 for k in set(d_w)|set(d_m) if d_m.get(k,0)-d_w.get(k,0)>=th)
        f.write('\nresidues losing >=0.20 contact freq in mut: B %d, AC %d\n'%(lost(wbf,mbf),lost(waf,maf)))
        f.write('residues gaining >=0.20 contact freq in mut: B %d, AC %d\n'%(gain(wbf,mbf),gain(waf,maf)))
    print('\n--- top interface contact LOSSES in R361H (mut-WT, by side) ---')
    for label,wf,mf in [('SMAD4-B',wbf,mbf),('SMAD3-AC',waf,maf)]:
        ks=sorted(set(wf)|set(mf), key=lambda k:(mf.get(k,0)-wf.get(k,0)))
        print(' %s:'%label)
        for k in ks[:8]:
            w=wf.get(k,0); m=mf.get(k,0)
            if m-w>=0: break
            print('   %-12s WT %.2f -> mut %.2f  (%+.2f)'%(fmtkey(k),w,m,m-w))
    print('\nfull table -> %s'%OUT)

if __name__=='__main__': main()
