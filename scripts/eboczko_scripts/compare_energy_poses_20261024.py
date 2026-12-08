#!/usr/bin/env python3
"""Slice a gmx_MMPBSA per-frame energy CSV (-eo output) by pose time-windows, to see whether the
MM/GBSA score changes across the ligand's pose transitions.

The per-frame DELTA TOTAL is read from the CSV's 'Delta (Complex - Receptor - Ligand)' section.
Frame index -> time = t0 + frame*dt_ns (set per source: score_pair holo interface = t0 20, dt 0.1;
decomp ligand-binding = t0 20, dt 0.4).

    /home/rad/miniconda3/envs/md_tools/bin/python3 compare_energy_poses_20261024.py \
        --csv ~/Desktop/claude_out/score_CAP_S1_178_092423/holo/full_protein_B_vs_AC/FINAL_RESULTS_MMPBSA.csv \
        --t0 20 --dt-ns 0.1 --bounds-ns 0,66,74,78,82,100 --label "B-vs-AC interface" \
        --out ~/Desktop/claude_out/energy_poses_CAP_S1_interface
"""
import argparse
from pathlib import Path
import numpy as np

def parse_eo(csv):
    lines=Path(csv).read_text().splitlines()
    di=next((i for i,l in enumerate(lines) if 'delta' in l.lower() and 'complex' in l.lower()), None)
    if di is None: di=next((i for i,l in enumerate(lines) if l.strip().lower().startswith('delta')), None)
    if di is None: raise SystemExit('FAIL: no Delta section found in %s'%csv)
    hi=next(j for j in range(di+1,len(lines)) if 'frame' in lines[j].lower())
    hdr=[c.strip().upper() for c in lines[hi].split(',')]
    ti=max(k for k,c in enumerate(hdr) if c=='TOTAL')
    rows=[]
    for l in lines[hi+1:]:
        c=l.split(',')
        if not c or not c[0].strip().lstrip('-').isdigit(): break
        try: rows.append((int(c[0]), float(c[ti])))
        except (ValueError,IndexError): break
    if not rows: raise SystemExit('FAIL: no per-frame rows parsed (TOTAL col %d)'%ti)
    return rows, ti

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--csv',required=True); ap.add_argument('--t0',type=float,default=20.0)
    ap.add_argument('--dt-ns',type=float,required=True,dest='dt'); ap.add_argument('--bounds-ns',default='0,66,74,78,82,100')
    ap.add_argument('--label',default='energy'); ap.add_argument('--out',required=True)
    a=ap.parse_args()
    rows,ti=parse_eo(a.csv)
    t=[a.t0+fr*a.dt for fr,_ in rows]; e=[tot for _,tot in rows]
    b=[float(x) for x in a.bounds_ns.split(',')]; segs=list(zip(b[:-1],b[1:]))
    L=['=== %s: per-frame MM/GBSA sliced by pose window ==='%a.label,
       '%d frames parsed (TOTAL = CSV col %d) | time %.1f-%.1f ns | overall mean %.2f kcal/mol'
       %(len(rows),ti,t[0],t[-1],float(np.mean(e))),'',
       'pose window        n     mean ΔG      std     (more negative = stronger)']
    seg_means=[]
    for lo,hi in segs:
        v=[e[i] for i in range(len(t)) if lo<=t[i]<hi]
        if not v: L.append('  %5.0f-%-5.0f ns   (no frames in window)'%(lo,hi)); continue
        m=float(np.mean(v)); s=float(np.std(v)); seg_means.append((lo,hi,m,len(v)))
        L.append('  %5.0f-%-5.0f ns  %4d   %8.2f   %6.2f'%(lo,hi,len(v),m,s))
    if len(seg_means)>=2:
        best=min(seg_means,key=lambda x:x[2]); worst=max(seg_means,key=lambda x:x[2])
        L += ['','strongest window: %.0f-%.0f ns (%.2f)'%(best[0],best[1],best[2]),
              'weakest   window: %.0f-%.0f ns (%.2f)'%(worst[0],worst[1],worst[2]),
              'spread across poses: %.2f kcal/mol'%(worst[2]-best[2])]
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    (out/'energy_by_pose.txt').write_text('\n'.join(L)+'\n')
    np.savetxt(out/'energy_trace.dat',np.c_[t,e],fmt='%.3f %.3f',header='time_ns deltaG_kcal')
    print('\n'.join(L),flush=True); print('\nwritten -> %s'%out,flush=True)

if __name__=='__main__': main()
