#!/usr/bin/env python3
"""Lesion arm-persistence: does the ligand's cationic arm HOLD the Asp408 salt bridge over the MD?
The decisive test of the DIRECT lesion-repair hypothesis — Ro's amidino-thiouronium (or Go's
dimethylamino) arm mimicking the lost Arg361 at SMAD3 Asp408. Tracks, per frame:
  arm-N -> Asp408 carboxyl O   (the mimic salt bridge)
  arm-N -> Lys409 NZ, ligand -> Asp408, His361 -> Asp408 (context).
Arm-N = non-ring ligand nitrogen (geometry-perceived). Run on the holo build (Ro_LESION / Go_LESION).

    .../md_tools/bin/python3 arm_persistence_20261026.py --prep <holo prep> --lig R31 --out <dir>
"""
import argparse, os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
from pathlib import Path
import numpy as np, MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

LES_ASP=('A',408); ASP_O={'OD1','OD2'}; LES_LYS=('A',409); LYS_N={'NZ'}; LES_HIS=('B',361)
SB=3.5; HB=4.0

def itp_rows(p,ch):
    rows=[]; sec=''
    for l in Path(p).read_text().splitlines():
        s=l.split(';')[0].strip()
        if s.startswith('['): sec=s.strip('[] ').strip(); continue
        if sec=='atoms' and s and s.split()[0].isdigit():
            w=s.split(); rows.append((ch,int(w[2]),w[3],w[4]))
    return rows
def elem(nm): return next((c for c in nm if c.isalpha()),'?')
def ring_nodes(adj):
    ring=set()
    edges=[(u,v) for u in adj for v in adj[u] if u<v]
    for u,v in edges:
        seen={u}; st=[u]; found=False
        while st and not found:
            x=st.pop()
            for y in adj[x]:
                if (x==u and y==v) or (x==v and y==u): continue
                if y==v: found=True; break
                if y not in seen: seen.add(y); st.append(y)
        if found: ring.add(u); ring.add(v)
    return ring
def dmin(A,B,box):
    if len(A)==0 or len(B)==0: return float('nan')
    return float(distance_array(np.asarray(A,dtype=np.float32),np.asarray(B,dtype=np.float32),box=box).min())

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--prep',required=True); ap.add_argument('--lig',required=True); ap.add_argument('--out',required=True)
    ap.add_argument('--start-ps',type=float,default=0.0,dest='s')
    a=ap.parse_args(); prep=Path(a.prep); sh=prep/'shared'
    tbl=[]; [tbl.extend(itp_rows(sh/('chain_%s.itp'%c),c)) for c in 'ABC']; nprot=len(tbl)
    def sel(ch,rid,names=None): return [i for i,(c,r,rn,nm) in enumerate(tbl) if c==ch and r==rid and (names is None or nm in names)]
    aspO=sel(*LES_ASP,ASP_O); lysN=sel(*LES_LYS,LYS_N); his=[i for i in sel(*LES_HIS) if elem(tbl[i][3])!='H']
    if not aspO: raise SystemExit('FAIL: no Asp408 carboxyl O')
    u=mda.Universe(str(prep/'md_100ns.tpr'),str(prep/'md_100ns.xtc'))
    prot=u.atoms[:nprot]
    AspO=prot[np.array(aspO)]; LysN=prot[np.array(lysN)] if lysN else None; His=prot[np.array(his)] if his else None
    ligH=u.select_atoms('resname %s and not name H*'%a.lig)
    if len(ligH)==0: raise SystemExit('FAIL: no heavy %s atoms'%a.lig)
    el=[elem(at.name) for at in ligH]
    # arm N = non-ring nitrogen, from first-frame heavy-atom bond graph
    xyz=ligH.positions; adj={i:set() for i in range(len(ligH))}
    for i in range(len(ligH)):
        for j in range(i+1,len(ligH)):
            d=float(np.linalg.norm(xyz[i]-xyz[j])); cut=2.2 if (el[i] in 'SP' or el[j] in 'SP') else 1.9
            if 0.4<d<=cut: adj[i].add(j); adj[j].add(i)
    ring=ring_nodes(adj)
    armN=[i for i in range(len(ligH)) if el[i]=='N' and i not in ring]
    allN=[i for i in range(len(ligH)) if el[i]=='N']
    armsel=ligH[np.array(armN)] if armN else None; allNsel=ligH[np.array(allN)] if allN else None
    print('%s: %d heavy atoms | %d N total | %d non-ring(arm) N'%(a.lig,len(ligH),len(allN),len(armN)),flush=True)

    rows=[]
    for ts in u.trajectory:
        if ts.time<a.s: continue
        b=ts.dimensions
        rows.append((ts.time,
            dmin(armsel.positions,AspO.positions,b) if armsel is not None else float('nan'),
            dmin(allNsel.positions,AspO.positions,b) if allNsel is not None else float('nan'),
            dmin(ligH.positions,AspO.positions,b),
            dmin(armsel.positions,LysN.positions,b) if (armsel is not None and LysN is not None) else float('nan'),
            dmin(His.positions,AspO.positions,b) if His is not None else float('nan')))
    t=np.array([r[0] for r in rows]); arm=np.array([r[1] for r in rows])
    anyN=np.array([r[2] for r in rows]); ligd=np.array([r[3] for r in rows])
    armlys=np.array([r[4] for r in rows]); hisd=np.array([r[5] for r in rows])
    n=len(t); va=arm[~np.isnan(arm)]
    def pct(x,c): return 100*np.mean(x<=c) if len(x) else float('nan')
    verdict=('HOLDS (arm salt bridge intact >=70%% of run)' if pct(va,HB)>=70 else
             'PARTIAL (intact 30-70%%)' if pct(va,HB)>=30 else
             'DOES NOT HOLD (arm leaves Asp408 — direct mimicry not sustained)')
    L=['=== %s lesion arm-persistence (%d frames, %g-%g ns) ==='%(a.lig,n,t[0]/1000,t[-1]/1000),
       'arm-N -> Asp408 carboxyl:  mean %.2f  min %.2f  max %.2f A'%(np.nanmean(arm),np.nanmin(arm),np.nanmax(arm)),
       '  salt bridge <=%.1f A: %.0f%% of frames | H-bond <=%.1f A: %.0f%%'%(SB,pct(va,SB),HB,pct(va,HB)),
       'any ligand N -> Asp408:    mean %.2f A (<=%.1f: %.0f%%)'%(np.nanmean(anyN),HB,pct(anyN[~np.isnan(anyN)],HB)),
       'ligand -> Asp408 (any atom): mean %.2f A (<=4.5: %.0f%%)  [does it even stay near the lesion]'%(np.nanmean(ligd),100*np.mean(ligd<=4.5)),
       'arm-N -> Lys409 NZ:        mean %.2f A (<=%.1f: %.0f%%)'%(np.nanmean(armlys),HB,pct(armlys[~np.isnan(armlys)],HB)),
       'His361 -> Asp408 (lesion): mean %.2f A (<=4.0: %.0f%%)  [the native bond His cannot make]'%(np.nanmean(hisd),100*np.mean(hisd<=4.0)),
       '','VERDICT: '+verdict,'',
       'arm-N -> Asp408 trace (ns:A, every ~2 ns):',
       ' '.join('%.0f:%.1f'%(t[i]/1000,arm[i]) for i in range(0,n,max(1,n//50)))]
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    (out/'arm_persistence.txt').write_text('\n'.join(L)+'\n')
    np.savetxt(out/'arm_trace.dat',np.c_[t/1000,arm,anyN,ligd,armlys,hisd],fmt='%.3f',
               header='time_ns armN_asp408 anyN_asp408 lig_asp408 armN_lys409 his361_asp408')
    print('\n'.join(L),flush=True); print('\n-> %s'%out,flush=True)

if __name__=='__main__': main()
