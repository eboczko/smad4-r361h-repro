#!/usr/bin/env python3
"""Molecular-glue test: does the ligand engage SMAD4-B and SMAD3-A residues that are NOT otherwise in
direct contact (glue), vs sit in a pre-existing B-A interface? Compares a trajectory's direct B<->A
residue-pair contacts (and, if a ligand is given, CAP-MEDIATED B<->A bridges) over a window.

Run on holo (bridge window) AND apo and compare the direct B-A interface at the ligand region.

    .../md_tools/bin/python3 analyze_interface_glue_20261024.py --prep <prep> --out <dir> \
        [--lig CAP] [--start-ps 0 --end-ps 66000] [--bres 314-375] [--ares 228-255] [--cut 4.5]
"""
import argparse, os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
from collections import defaultdict
from pathlib import Path
import numpy as np, MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

def itp_rows(p,ch):
    out=[]; sec=''
    for l in Path(p).read_text().splitlines():
        s=l.split(';')[0].strip()
        if s.startswith('['): sec=s.strip('[] ').strip(); continue
        if sec=='atoms' and s and s.split()[0].isdigit():
            w=s.split(); out.append((ch,int(w[2]),w[3],w[4],w[4].lstrip('0123456789')[0]))
    return out
def rng(s): a,b=s.split('-'); return set(range(int(a),int(b)+1))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--prep',required=True); ap.add_argument('--out',required=True); ap.add_argument('--lig')
    ap.add_argument('--start-ps',type=float,default=0.0,dest='s'); ap.add_argument('--end-ps',type=float,default=1e12,dest='e')
    ap.add_argument('--bres',default='314-375'); ap.add_argument('--ares',default='228-255'); ap.add_argument('--cut',type=float,default=4.5)
    a=ap.parse_args(); prep=Path(a.prep); sh=prep/'shared'
    tbl=[]; [tbl.extend(itp_rows(sh/('chain_%s.itp'%c),c)) for c in 'ABC']
    nprot=len(tbl); bset=rng(a.bres); aset=rng(a.ares)
    bi=[i for i,r in enumerate(tbl) if r[0]=='B' and r[1] in bset and r[4]!='H']
    ai=[i for i,r in enumerate(tbl) if r[0]=='A' and r[1] in aset and r[4]!='H']
    bres=np.array([tbl[i][1] for i in bi]); ares=np.array([tbl[i][1] for i in ai])
    u=mda.Universe(str(prep/'md_100ns.tpr'),str(prep/'md_100ns.xtc'))
    B=u.atoms[np.array(bi)]; A=u.atoms[np.array(ai)]
    lig=u.select_atoms('resname %s and not name H*'%a.lig) if a.lig else None
    direct=defaultdict(int); mediated=defaultdict(int); nd=[]; nm=[]; nfr=0
    for ts in u.trajectory:
        if ts.time<a.s or ts.time>a.e: continue
        box=ts.dimensions
        D=distance_array(B.positions,A.positions,box=box)
        hit=D<=a.cut; rows,cols=np.where(hit)
        dp=set(zip(bres[rows].tolist(),ares[cols].tolist()))
        for p in dp: direct[p]+=1
        nd.append(len(dp))
        if lig is not None and len(lig):
            bc=set(bres[np.where((distance_array(B.positions,lig.positions,box=box)<=a.cut).any(1))[0]].tolist())
            ac=set(ares[np.where((distance_array(A.positions,lig.positions,box=box)<=a.cut).any(1))[0]].tolist())
            med={(b,c) for b in bc for c in ac if (b,c) not in dp}
            for p in med: mediated[p]+=1
            nm.append(len(med))
        nfr+=1
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    L=['=== interface glue: SMAD4-B(%s) <-> SMAD3-A(%s), cut %.1f A, %d frames (%.0f-%.0f ps) ==='
       %(a.bres,a.ares,a.cut,nfr,a.s,min(a.e,1e9)),
       'DIRECT B-A residue-pair contacts: mean %.1f pairs/frame'%(np.mean(nd) if nd else 0),
       'top direct pairs (freq):']
    for (b,c),n in sorted(direct.items(),key=lambda x:-x[1])[:15]:
        if n/nfr<0.2: break
        L.append('   B:%d - A:%d   %3.0f%%'%(b,c,100*n/nfr))
    if a.lig:
        L+=['','CAP-MEDIATED B-A bridges (both contact CAP, NOT each other): mean %.1f pairs/frame'%(np.mean(nm) if nm else 0),
            'top CAP-bridged pairs (freq):']
        for (b,c),n in sorted(mediated.items(),key=lambda x:-x[1])[:15]:
            if n/nfr<0.2: break
            L.append('   B:%d =CAP= A:%d   %3.0f%%'%(b,c,100*n/nfr))
    txt='\n'.join(L)+'\n'; (out/'glue.txt').write_text(txt); print(txt,flush=True); print('-> %s'%out,flush=True)

if __name__=='__main__': main()
