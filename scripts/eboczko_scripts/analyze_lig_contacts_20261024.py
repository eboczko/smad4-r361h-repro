#!/usr/bin/env python3
"""Per-residue ligand-contact frequency over an MD trajectory: which protein residues the ligand
actually touches, and how persistently, across the equilibrated window.

Chain/resid/resname come from the build's own chain_*.itp (author numbering, chain-aware) mapped by
atom order -- the same proven mapping used elsewhere, so the residue labels are exact. PBC handled by
minimum-image distances (no reassembly needed).

    # self-test (first in-window frame only, ~seconds) -- verify atom counts + a sane contact list:
    /home/rad/miniconda3/envs/md_tools/bin/python3 analyze_lig_contacts_20261024.py \
        --prep <build/.../prep> --lig CAP --selftest

    # full run:
    /home/rad/miniconda3/envs/md_tools/bin/python3 analyze_lig_contacts_20261024.py \
        --prep <build/.../prep> --lig CAP --out ~/Desktop/claude_out/contacts_CAP_S1
"""
import argparse, os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
from collections import defaultdict
from pathlib import Path
import numpy as np, MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

def itp_table(p, chain):
    rows=[]; sec=''
    for l in Path(p).read_text().splitlines():
        s=l.split(';')[0].strip()
        if s.startswith('['): sec=s.strip('[] ').strip(); continue
        if sec!='atoms' or not s: continue
        w=s.split()
        if len(w)>=5 and w[0].isdigit():
            nm=w[4]; rows.append((chain,int(w[2]),w[3],nm,nm.lstrip('0123456789')[0]))
    return rows

def build(prep, lig):
    shared=prep/'shared'
    tbl=[]
    for c in 'ABC': tbl += itp_table(shared/('chain_%s.itp'%c), c)
    nprot=len(tbl)
    heavy_idx=[i for i,r in enumerate(tbl) if r[4]!='H']
    heavy_key=[(tbl[i][0],tbl[i][1],tbl[i][2]) for i in heavy_idx]   # (chain,resid,resname)
    reskeys=sorted(set(heavy_key), key=lambda k:('ABC'.index(k[0]), k[1]))
    keyidx={k:i for i,k in enumerate(reskeys)}
    atom_res=np.array([keyidx[k] for k in heavy_key])
    u=mda.Universe(str(prep/'md_100ns.tpr'), str(prep/'md_100ns.xtc'))
    if len(u.atoms) < nprot: raise SystemExit('FAIL: traj has %d atoms < protein %d'%(len(u.atoms),nprot))
    ph=u.atoms[np.array(heavy_idx)]
    ligsel=u.select_atoms('resname %s and not name H*'%lig)
    if len(ligsel)==0: raise SystemExit('FAIL: no heavy atoms for resname %s'%lig)
    return u, ph, ligsel, atom_res, reskeys, nprot

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--prep',required=True); ap.add_argument('--lig',required=True)
    ap.add_argument('--out'); ap.add_argument('--cut',type=float,default=4.0)
    ap.add_argument('--start-ps',type=float,default=20000.0,dest='start_ps')
    ap.add_argument('--selftest',action='store_true')
    a=ap.parse_args(); prep=Path(a.prep)
    u,ph,lig,atom_res,reskeys,nprot=build(prep,a.lig)
    print('protein heavy atoms %d (of %d) | %s heavy atoms %d | residues %d | cut %.1f A | window >=%g ps'
          %(len(ph),nprot,a.lig,len(lig),len(reskeys),a.cut,a.start_ps), flush=True)

    counts=np.zeros(len(reskeys)); nfr=0; first=None
    for ts in u.trajectory:
        if ts.time < a.start_ps: continue
        d=distance_array(ph.positions, lig.positions, box=ts.dimensions)
        hit=d.min(axis=1) <= a.cut
        reshit=np.unique(atom_res[np.where(hit)[0]])
        counts[reshit]+=1; nfr+=1
        if first is None:
            first=sorted(((reskeys[ri], float(d.min(axis=1)[atom_res==ri].min())) for ri in reshit),
                         key=lambda x:x[1])
            if a.selftest:
                print('\nframe @ %g ps: %d residues within %.1f A of %s'%(ts.time,len(reshit),a.cut,a.lig), flush=True)
                for (ch,rid,rn),dmin in first[:20]:
                    print('  %s:%s%-4d  %.2f A'%(ch,rn,rid,dmin), flush=True)
                print('\nSELFTEST OK -- counts look sane? then run without --selftest for the full window.', flush=True)
                return
    if nfr==0: raise SystemExit('FAIL: no frames in window (>= %g ps)'%a.start_ps)
    freq=counts/nfr
    order=np.argsort(-freq)
    lines=['=== %s per-residue contact frequency (<= %.1f A, %d frames, window >=%g ps) ==='%(a.lig,a.cut,nfr,a.start_ps),
           'rank  residue        contact%%',]
    for ri in order:
        if freq[ri] < 0.05: break
        ch,rid,rn=reskeys[ri]
        lines.append('  %-3d  %s:%-3s%-5d  %5.1f%%'%(list(order).index(ri)+1, ch, rn, rid, 100*freq[ri]))
    txt='\n'.join(lines)+'\n'
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    (out/'contact_frequency.txt').write_text(txt)
    import csv
    with open(out/'contact_frequency.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['chain','resid','resname','contact_fraction'])
        for ri in order: w.writerow([reskeys[ri][0],reskeys[ri][1],reskeys[ri][2],'%.4f'%freq[ri]])
    print('\n'+txt, flush=True); print('written -> %s'%out, flush=True)

if __name__=='__main__': main()
