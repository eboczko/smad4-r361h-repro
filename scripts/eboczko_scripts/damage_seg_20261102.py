#!/usr/bin/env python3
"""WT vs mut interface dG (SMAD4-B vs SMAD3-AC) per 10 ns, from existing gmx_MMPBSA per-frame CSVs.
damage ddG = dG(mut) - dG(WT); more positive = R361H weakens the interface more."""
import argparse, numpy as np
from pathlib import Path
def delta_total(csv):
    lines=Path(csv).read_text().splitlines(); i=None
    for k,l in enumerate(lines):
        if 'delta' in l.lower() and k+1<len(lines) and lines[k+1].lstrip().startswith('Frame #'): i=k; break
    if i is None: raise SystemExit('no Delta section '+csv)
    hdr=[h.strip() for h in lines[i+1].split(',')]; fi=hdr.index('Frame #'); tt=hdr.index('TOTAL')
    out=[]
    for l in lines[i+2:]:
        p=l.split(',')
        if len(p)<=tt or not p[fi].strip().lstrip('-').isdigit(): break
        out.append((int(p[fi]),float(p[tt])))
    return np.array(out,float)
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--wt',required=True); ap.add_argument('--mut',required=True)
    ap.add_argument('--win-b',type=float,default=20.0); ap.add_argument('--dt-ns',type=float,default=0.1); ap.add_argument('--seg',type=float,default=10.0)
    a=ap.parse_args(); W=delta_total(a.wt); M=delta_total(a.mut)
    tw=a.win_b+(W[:,0]-1)*a.dt_ns; tm=a.win_b+(M[:,0]-1)*a.dt_ns
    print('  seg (ns)       WT dG     mut dG    damage ddG(mut-WT)')
    lo=a.win_b; end=max(tw[-1],tm[-1])
    while lo<end-1e-6:
        hi=lo+a.seg; mw=(tw>=lo)&(tw<hi); mm=(tm>=lo)&(tm<hi)
        if mw.any() and mm.any():
            w=W[mw,1].mean(); m=M[mm,1].mean(); print('  %5.0f-%-5.0f   %8.1f  %8.1f      %+8.2f'%(lo,hi,w,m,m-w))
        lo=hi
    print('  '+'-'*54)
    print('  %5.0f-%-5.0f   %8.1f  %8.1f      %+8.2f   (full)'%(a.win_b,end,W[:,1].mean(),M[:,1].mean(),M[:,1].mean()-W[:,1].mean()))
if __name__=='__main__': main()
