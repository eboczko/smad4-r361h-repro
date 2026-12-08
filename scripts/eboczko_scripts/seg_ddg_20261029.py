#!/usr/bin/env python3
"""Per-segment interface ΔΔG (holo − apo) from the gmx_MMPBSA per-frame Delta-TOTAL, overlaid with the
lesion bridge% from bridge_trace.dat. Reuses an existing matched score (NO recompute).

  python3 seg_ddg_20261029.py --pair <prelim100_dir> --trace <bridge_trace.dat> [--win-b 20 --win-e 100 --seg 10 --dt-ns 0.1]
"""
import argparse
import numpy as np
from pathlib import Path

def delta_total(csv):
    lines=Path(csv).read_text().splitlines()
    i=None
    for k,l in enumerate(lines):
        if 'delta' in l.lower() and k+1<len(lines) and lines[k+1].lstrip().startswith('Frame #'):
            i=k; break
    if i is None: raise SystemExit('no Delta section in %s'%csv)
    hdr=[h.strip() for h in lines[i+1].split(',')]
    fi=hdr.index('Frame #'); tt=hdr.index('TOTAL')
    out=[]
    for l in lines[i+2:]:
        p=l.split(',')
        if len(p)<=tt or not p[fi].strip().lstrip('-').isdigit(): break
        out.append((int(p[fi]), float(p[tt])))
    return np.array(out,float)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--pair',required=True); ap.add_argument('--trace',default=None)
    ap.add_argument('--win-b',type=float,default=20.0); ap.add_argument('--win-e',type=float,default=100.0)
    ap.add_argument('--seg',type=float,default=10.0); ap.add_argument('--dt-ns',type=float,default=0.1)
    a=ap.parse_args(); pair=Path(a.pair)
    H=delta_total(pair/'holo'/'full_protein_B_vs_AC'/'FINAL_RESULTS_MMPBSA.csv')
    A=delta_total(pair/'apo'/'full_protein_B_vs_AC'/'FINAL_RESULTS_MMPBSA.csv')
    th=a.win_b+(H[:,0]-1)*a.dt_ns; ta=a.win_b+(A[:,0]-1)*a.dt_ns
    br=None
    if a.trace:
        t,dB,dA=np.loadtxt(a.trace,unpack=True); br=(t,((dB<=4.5)&(dA<=4.5)).astype(float))
    print('  seg (ns)     holoΔG     apoΔG      ΔΔG    bridge%')
    lo=a.win_b
    while lo < a.win_e-1e-6:
        hi=min(lo+a.seg,a.win_e)
        mh=(th>=lo)&(th<hi); ma=(ta>=lo)&(ta<hi)
        if mh.any() and ma.any():
            hh=H[mh,1].mean(); aa=A[ma,1].mean(); bp=''
            if br is not None:
                mb=(br[0]>=lo)&(br[0]<hi)
                if mb.any(): bp='%3.0f%%'%(100*br[1][mb].mean())
            print('  %5.0f-%-5.0f %9.1f %9.1f  %+8.2f   %5s'%(lo,hi,hh,aa,hh-aa,bp))
        lo=hi
    print('  '+'-'*46)
    print('  %5.0f-%-5.0f %9.1f %9.1f  %+8.2f   (full = VERDICT check)'%(
        a.win_b,a.win_e,H[:,1].mean(),A[:,1].mean(),H[:,1].mean()-A[:,1].mean()))

if __name__=='__main__': main()
