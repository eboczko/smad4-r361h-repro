#!/usr/bin/env python3
"""Generalized lesion-bridge persistence: does the ligand keep linking SMAD4-B to SMAD3-A ACROSS the
lesion over the MD, through ANY residue pair (not just the Arg361-mimic arm->Asp408)?

Per frame, over the lesion-region windows (author numbering):
    dB = min dist(ligand heavy, SMAD4-B lesion-face heavy)   B in B_LES
    dA = min dist(ligand heavy, SMAD3-A lesion-face heavy)   A in A_LES
    bridge = (dB <= CUT) and (dA <= CUT)      # ligand simultaneously touches both faces
Also reports which B and A residues it bridges through (top by frequency), lesion-region residence,
and the classic His361/Asp408 distances for reference. Verdict from the % of frames that bridge.

Chain/resid from the build's chain_*.itp (proven mapping). PBC via minimum-image distance_array.

    .../md_tools/bin/python3 lesion_bridge_persistence_20261026.py --prep <holo prep> --lig R31 --out <dir>
"""
import argparse, os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
from collections import defaultdict
from pathlib import Path
import numpy as np, MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

B_LES = set(range(345,435))     # SMAD4-B lesion + adjacent MH2 face (covers His361 AND the 384-432 patch)
A_LES = set(range(400,420))     # SMAD3-A lesion loop (covers Asp408 AND the 412-417 extension)
HIS=('B',361); ASP=('A',408); ASP_O={'OD1','OD2'}
CUT=4.5

def itp_rows(p,ch):
    rows=[]; sec=''
    for l in Path(p).read_text().splitlines():
        s=l.split(';')[0].strip()
        if s.startswith('['): sec=s.strip('[] ').strip(); continue
        if sec=='atoms' and s and s.split()[0].isdigit():
            w=s.split(); rows.append((ch,int(w[2]),w[3],w[4]))
    return rows
def elem(nm): return next((c for c in nm if c.isalpha()),'?')

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--prep',required=True); ap.add_argument('--lig',required=True); ap.add_argument('--out',required=True)
    ap.add_argument('--start-ps',type=float,default=0.0,dest='s')
    a=ap.parse_args(); prep=Path(a.prep); sh=prep/'shared'
    tbl=[]; [tbl.extend(itp_rows(sh/('chain_%s.itp'%c),c)) for c in 'ABC']; nprot=len(tbl)
    heavyB={}; heavyA={}
    for i,(c,r,rn,nm) in enumerate(tbl):
        if elem(nm)=='H': continue
        if c=='B' and r in B_LES: heavyB.setdefault(r,[]).append(i)
        if c=='A' and r in A_LES: heavyA.setdefault(r,[]).append(i)
    if not heavyB or not heavyA: raise SystemExit('FAIL: no lesion-face atoms (B %d, A %d)'%(len(heavyB),len(heavyA)))
    aspO=[i for i,(c,r,rn,nm) in enumerate(tbl) if c==ASP[0] and r==ASP[1] and nm in ASP_O]
    hisH=[i for i,(c,r,rn,nm) in enumerate(tbl) if c==HIS[0] and r==HIS[1] and elem(nm)!='H']
    Bres=sorted(heavyB); Ares=sorted(heavyA)
    Bidx=[np.array(heavyB[r]) for r in Bres]; Aidx=[np.array(heavyA[r]) for r in Ares]

    u=mda.Universe(str(prep/'md_20ns.tpr'),str(prep/'md_20ns.xtc'))
    prot=u.atoms[:nprot]
    lig=u.select_atoms('resname %s and not name H*'%a.lig)
    if len(lig)==0: raise SystemExit('FAIL: no heavy %s atoms'%a.lig)
    AspO=prot[np.array(aspO)] if aspO else None; HisA=prot[np.array(hisH)] if hisH else None
    Bgrp=[prot[ix] for ix in Bidx]; Agrp=[prot[ix] for ix in Aidx]

    nfr=0; nbridge=0; nresid=0; dB_tr=[]; dA_tr=[]; t_tr=[]
    bfreq=defaultdict(int); afreq=defaultdict(int); hisd=[]; aspd=[]
    for ts in u.trajectory:
        if ts.time<a.s: continue
        box=ts.dimensions; lp=lig.positions
        dBr=np.array([distance_array(g.positions,lp,box=box).min() for g in Bgrp])
        dAr=np.array([distance_array(g.positions,lp,box=box).min() for g in Agrp])
        dB=dBr.min(); dA=dAr.min(); br=(dB<=CUT and dA<=CUT)
        nfr+=1; nbridge+=br; t_tr.append(ts.time/1000); dB_tr.append(dB); dA_tr.append(dA)
        if br:
            for r,d in zip(Bres,dBr):
                if d<=CUT: bfreq[r]+=1
            for r,d in zip(Ares,dAr):
                if d<=CUT: afreq[r]+=1
        if dB<=CUT or dA<=CUT: nresid+=1
        if AspO is not None: aspd.append(distance_array(lig.positions,AspO.positions,box=box).min())
        if HisA is not None: hisd.append(distance_array(lig.positions,HisA.positions,box=box).min())
    if nfr==0: raise SystemExit('FAIL: no frames')
    pb=100*nbridge/nfr
    verdict=('HOLDS (cross-lesion bridge intact >=50%% of run)' if pb>=50 else
             'PARTIAL (bridges 20-50%%)' if pb>=20 else
             'DOES NOT HOLD (ligand does not sustain a B<->A bridge across the lesion)')
    his_mean = float(np.mean(hisd)) if hisd else float('nan')
    his_pct  = 100*float(np.mean(np.array(hisd)<=4.0)) if hisd else 0.0
    asp_mean = float(np.mean(aspd)) if aspd else float('nan')
    asp_pct  = 100*float(np.mean(np.array(aspd)<=4.5)) if aspd else 0.0
    L=['=== %s lesion-BRIDGE persistence (%d frames, %g-%g ns) ==='%(a.lig,nfr,t_tr[0],t_tr[-1]),
       'cross-lesion bridge (B-face AND A-face, any residue, <=%.1f A): %.0f%% of frames'%(CUT,pb),
       'lesion-region residence (either face <=%.1f A): %.0f%%'%(CUT,100*nresid/nfr),
       'min dist to B-face: mean %.1f A | to A-face: mean %.1f A'%(np.mean(dB_tr),np.mean(dA_tr)),
       'His361->lig: mean %.1f A (<=4: %.0f%%) | Asp408->lig: mean %.1f A (<=4.5: %.0f%%)'%(
           his_mean,his_pct,asp_mean,asp_pct),
       '', 'VERDICT: '+verdict, '']
    if bfreq or afreq:
        L.append('bridges THROUGH (residues contacted during bridge frames, top):')
        topB=sorted(bfreq.items(),key=lambda x:-x[1])[:6]; topA=sorted(afreq.items(),key=lambda x:-x[1])[:6]
        L.append('  SMAD4-B: '+' '.join('%d(%.0f%%)'%(r,100*n/nfr) for r,n in topB))
        L.append('  SMAD3-A: '+' '.join('%d(%.0f%%)'%(r,100*n/nfr) for r,n in topA))
    L+=['','B-face / A-face min-dist trace (ns: dB/dA, every ~1 ns):',
        ' '.join('%.0f:%.1f/%.1f'%(t_tr[i],dB_tr[i],dA_tr[i]) for i in range(0,nfr,max(1,nfr//20)))]
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    (out/'bridge_persistence.txt').write_text('\n'.join(L)+'\n')
    np.savetxt(out/'bridge_trace.dat',np.c_[t_tr,dB_tr,dA_tr],fmt='%.3f',header='time_ns dB_Bface dA_Aface')
    print('\n'.join(L),flush=True); print('\n-> %s'%out,flush=True)

if __name__=='__main__': main()
