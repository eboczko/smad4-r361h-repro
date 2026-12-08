#!/usr/bin/env python3
"""Per-frame Ca-RMSD of the complex (+ optional ligand RMSD) over a trajectory, with a per-10 ns
summary -- an equilibration/stability diagnostic. Each frame is superposed on protein Ca (ref=frame 0);
the ligand RMSD is then measured in that fitted frame (= how far the ligand drifts in the pocket).

  python3 rmsd_traj_20261102.py --prep <prep> --base md_100ns [--lig R31] [--seg 10] [--ref-ns 0]
"""
import argparse, os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
import numpy as np, MDAnalysis as mda
from MDAnalysis.analysis import rms
from pathlib import Path

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--prep'); ap.add_argument('--base',default='md_100ns')
    ap.add_argument('--tpr'); ap.add_argument('--xtc')
    ap.add_argument('--lig',default=None); ap.add_argument('--seg',type=float,default=10.0)
    ap.add_argument('--ref-ns',type=float,default=0.0,dest='ref_ns')
    a=ap.parse_args()
    tpr = a.tpr or str(Path(a.prep)/(a.base+'.tpr'))
    xtc = a.xtc or str(Path(a.prep)/(a.base+'.xtc'))
    u=mda.Universe(tpr, xtc)
    if a.ref_ns == 0.0:
        refi = 0
    else:
        times=np.array([ts.time for ts in u.trajectory])/1000.0
        refi=int(np.argmin(np.abs(times-a.ref_ns)))
    gsel=['resname %s and not name H*'%a.lig] if a.lig else None
    R=rms.RMSD(u, u, select='protein and name CA', groupselections=gsel, ref_frame=refi)
    R.run()
    res=R.results.rmsd
    t=res[:,1]/1000.0; ca=res[:,2]; lig=res[:,3] if a.lig else None
    print('=== %s RMSD  (%d frames, %.0f-%.0f ns, ref=frame %d) ==='%(a.base,len(t),t[0],t[-1],refi),flush=True)
    print('  seg (ns)     <Ca RMSD>'+('   <lig RMSD>' if a.lig else '')+'   (A)',flush=True)
    lo=np.floor(t[0]/a.seg)*a.seg
    while lo < t[-1]-1e-6:
        m=(t>=lo)&(t<lo+a.seg)
        if m.any():
            line='  %5.0f-%-5.0f    %6.2f'%(lo,lo+a.seg,ca[m].mean())
            if a.lig is not None: line+='       %6.2f'%lig[m].mean()
            print(line,flush=True)
        lo+=a.seg
    print('  '+'-'*40,flush=True)
    line='  overall       %6.2f'%ca.mean()
    if a.lig is not None: line+='       %6.2f'%lig.mean()
    print(line,flush=True)
    print('  Ca: min %.2f max %.2f last-20ns-mean %.2f'%(ca.min(),ca.max(),ca[t>=t[-1]-20].mean()),flush=True)
    if a.lig is not None:
        print('  lig: min %.2f max %.2f last-20ns-mean %.2f'%(lig.min(),lig.max(),lig[t>=t[-1]-20].mean()),flush=True)

if __name__=='__main__': main()
