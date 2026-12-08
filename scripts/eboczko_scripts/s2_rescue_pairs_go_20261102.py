#!/usr/bin/env python3
"""Does Ro@S2 re-form the native B(SMAD4)<->AC(SMAD3) contacts that R361H broke?
WT,mut = COM pdb+traj (author numbering, 20-100 ns, imaged); S2apo,S2holo = raw md tpr+xtc
(sequential numbering -> author via offsets; full system, box min-image; 100-200 ns converged window).
Pairs keyed chain+resid (resname-agnostic, so Arg361->His361 lines up)."""
import numpy as np
from pathlib import Path
from collections import defaultdict
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance

L='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300'
MM=L+'/05_analysis/mmpbsa_gb_pairwise_20_100ns'
LMD=L+'/07_ligand_md'
CUT=4.5
OUT=Path('/home/rad/Desktop/claude_out/s2_rescue_pairs_go_20261102.txt')
S2A=LMD+'/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep'
S2H=LMD+'/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/holo/prep'
SYS=[('WT',   MM+'/03_wt/_GMXMMPBSA_COM.pdb',    MM+'/03_wt/COM_traj_0.xtc',    'pdb',None,None,1),
     ('mut',  MM+'/04_R361H/_GMXMMPBSA_COM.pdb', MM+'/04_R361H/COM_traj_0.xtc', 'pdb',None,None,1),
     ('S2apo',S2A+'/md_100ns.tpr',               S2A+'/md_100ns.xtc',           'tpr',20000,100000,5),
     ('S2holo',S2H+'/md_100ns.tpr',              S2H+'/md_100ns.xtc',           'tpr',20000,100000,5)]
SEQ2AUTH={'A':227,'B':115,'C':-202}

def prot_segs(u):
    return [s for s in u.segments if len(s.residues)>30]

def build(u,seq=False):
    OFF=SEQ2AUTH if seq else {'A':0,'B':0,'C':0}
    segs=prot_segs(u)
    if len(segs)<3: raise RuntimeError('found %d protein segments'%len(segs))
    segs=segs[:3]
    Bseg=segs[1]; ACpairs=[(segs[0],'A'),(segs[2],'C')]
    Bat=Bseg.atoms.select_atoms('not name H*')
    Blab=np.array(['B%d'%(r+OFF['B']) for r in Bat.resids]); Bname={'B%d'%(a.resid+OFF['B']):a.resname for a in Bat}
    ACat=None; AClab=[]; ACname={}
    for seg,lb in ACpairs:
        at=seg.atoms.select_atoms('not name H*')
        ACat=at if ACat is None else ACat+at
        AClab.append(np.array(['%s%d'%(lb,r+OFF[lb]) for r in at.resids]))
        for a in at: ACname['%s%d'%(lb,a.resid+OFF[lb])]=a.resname
    AClab=np.concatenate(AClab)
    sizes=[len(s.residues) for s in segs]
    return Bat,Blab,ACat,AClab,{**Bname,**ACname},sizes,[(s.residues.resids.min(),s.residues.resids.max()) for s in segs]

def run_system(label,topo,traj,kind,tb,te,stride):
    u=mda.Universe(topo,traj)
    Bat,Blab,ACat,AClab,nm,sizes,rng=build(u,seq=(kind=='tpr'))
    cnt=defaultdict(int); nfr=0
    for ts in u.trajectory[::stride]:
        if tb is not None and ts.time<tb: continue
        if te is not None and ts.time>te: break
        dim=ts.dimensions
        box=dim if (kind=='tpr' and dim is not None and np.all(dim[:3]>1)) else None
        p=capped_distance(Bat.positions,ACat.positions,CUT,box=box,return_distances=False)
        nfr+=1
        if len(p)==0: continue
        uq=np.unique(np.stack([Blab[p[:,0]],AClab[p[:,1]]],1),axis=0)
        for b,a in uq: cnt[(b,a)]+=1
    freq={k:v/nfr for k,v in cnt.items()}
    ligtouch={}
    if kind=='tpr':
        lg=u.select_atoms('resname GOP and not name H*')
        if len(lg):
            prot=u.select_atoms('protein and not name H*')
            def au(s): return 'A%d'%(s+227) if s<=198 else ('B%d'%(s+115) if s<=431 else 'C%d'%(s-202))
            plab=np.array([au(r) for r in prot.resids])
            lc=defaultdict(int); lf=0
            for ts in u.trajectory[::stride]:
                if tb is not None and ts.time<tb: continue
                if te is not None and ts.time>te: break
                dim=ts.dimensions; box=dim if np.all(dim[:3]>1) else None
                p=capped_distance(lg.positions,prot.positions,CUT,box=box,return_distances=False)
                lf+=1
                if len(p)==0: continue
                for r in np.unique(plab[p[:,1]]): lc[r]+=1
            ligtouch={k:v/lf for k,v in lc.items()}
    return freq,nm,sizes,rng,nfr,ligtouch

def main():
    OUT.parent.mkdir(parents=True,exist_ok=True)
    R={}; NAME={}; LIG={}
    for label,topo,traj,kind,tb,te,st in SYS:
        f,nm,sizes,rng,nfr,lig=run_system(label,topo,traj,kind,tb,te,st)
        R[label]=f; NAME.update(nm); LIG[label]=lig
        print('[%s] frames=%d  chain sizes(A,B,C)=%s  resid ranges=%s'%(label,nfr,sizes,rng))
    wt,mu,sa,sh=R['WT'],R['mut'],R['S2apo'],R['S2holo']
    def disp(key):
        b,a=key; return '%s%s/%s'%(NAME.get(b,'?'),b[1:],b[0]), '%s%s/%s'%(NAME.get(a,'?'),a[1:],a[0])
    lost=sorted((k for k in wt if wt[k]>=0.30 and wt[k]-mu.get(k,0)>=0.30),key=lambda k:-(wt[k]-mu.get(k,0)))
    with open(OUT,'w') as fo:
        fo.write('Ro@S2 rescue of R361H-broken native B<->AC contacts (cut %.1f A)\n'%CUT)
        fo.write('cols: WT mut S2apo S2holo | dLig=holo-apo (restore if S2holo>=0.30 & dLig>=0.20)\n\n')
        hdr='  %-13s %-13s %6s %6s %6s %6s  %6s\n'%('SMAD4-B','SMAD3-AC','WT','mut','S2apo','S2holo','dLig')
        fo.write('NATIVE PAIRS LOST IN MUT:\n'+hdr)
        rescued=[]; present=0
        for k in lost:
            bD,aD=disp(k); w=wt[k]; m=mu.get(k,0); a_=sa.get(k,0); h=sh.get(k,0); d=h-a_
            fo.write('  %-13s %-13s %6.2f %6.2f %6.2f %6.2f  %+6.2f\n'%(bD,aD,w,m,a_,h,d))
            if (a_+h)>0: present+=1
            if h>=0.30 and d>=0.20: rescued.append((k,w,m,a_,h))
        fo.write('\nRESCUE: %d of %d mut-lost native pairs re-formed by Ro@S2 (S2holo>=0.30 & holo-apo>=0.20)\n'%(len(rescued),len(lost)))
        fo.write('  (%d of %d lost pairs exist at all in S2 build after offset mapping)\n'%(present,len(lost)))
        for k,w,m,a_,h in rescued:
            bD,aD=disp(k); fo.write('  + %-13s %-13s  WT %.2f mut %.2f  apo %.2f -> holo %.2f\n'%(bD,aD,w,m,a_,h))
        allk=set(sa)|set(sh); gain=sorted(allk,key=lambda k:-(sh.get(k,0)-sa.get(k,0)))
        fo.write('\nLIGAND-EFFECT PAIRS (S2holo - S2apo >= 0.30):\n  %-13s %-13s %6s %6s %6s %6s\n'%('SMAD4-B','SMAD3-AC','apo','holo','dLig','WT'))
        n=0
        for k in gain:
            d=sh.get(k,0)-sa.get(k,0)
            if d<0.30: break
            bD,aD=disp(k); fo.write('  %-13s %-13s %6.2f %6.2f %+6.2f %6.2f\n'%(bD,aD,sa.get(k,0),sh.get(k,0),d,wt.get(k,0))); n+=1
            if n>=40: break
        top=sorted(LIG.get('S2holo',{}).items(),key=lambda x:-x[1])[:15]
        fo.write('\nRo (R31) contact site in S2holo (author resid: freq): %s\n'%(', '.join('%s:%.2f'%(r,v) for r,v in top)))
    print('\nNATIVE PAIRS LOST IN MUT -> does Ro@S2 restore?  (WT/mut/S2apo/S2holo)')
    print('  %-12s %-12s %5s %5s %5s %5s'%('SMAD4-B','SMAD3-AC','WT','mut','apo','holo'))
    for k in lost[:20]:
        bD,aD=disp(k); print('  %-12s %-12s %5.2f %5.2f %5.2f %5.2f'%(bD,aD,wt[k],mu.get(k,0),sa.get(k,0),sh.get(k,0)))
    rescued=[k for k in lost if sh.get(k,0)>=0.30 and sh.get(k,0)-sa.get(k,0)>=0.20]
    print('\nRESCUE: %d of %d mut-lost native pairs re-formed by Ro@S2'%(len(rescued),len(lost)))
    print('full table -> %s'%OUT)

if __name__=='__main__': main()
