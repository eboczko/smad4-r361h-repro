#!/usr/bin/env python3
"""Characterise ligand poses across a (fitted) viz trajectory: CAP heavy-atom RMSD per frame (to
locate the pose transitions) + per-SEGMENT contact fingerprint (which residues each pose engages).
Frame numbers match the exported viz trajectory exactly (cap_s1_traj.xtc).

    /home/rad/miniconda3/envs/md_tools/bin/python3 analyze_pose_segments_20261024.py \
        --ref  ~/Desktop/claude_out/cap_s1_figure/cap_s1_ref_chains.pdb \
        --traj ~/Desktop/claude_out/cap_s1_figure/cap_s1_traj.xtc \
        --lig CAP --bounds 0,330,370,390,410,500 --out ~/Desktop/claude_out/pose_segments_CAP_S1
"""
import argparse, os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
from collections import defaultdict
from pathlib import Path
import numpy as np, MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--ref',required=True); ap.add_argument('--traj',required=True)
    ap.add_argument('--lig',required=True); ap.add_argument('--out',required=True)
    ap.add_argument('--bounds',default='0,330,370,390,410,500'); ap.add_argument('--cut',type=float,default=4.0)
    a=ap.parse_args()
    u=mda.Universe(a.ref,a.traj)
    lig=u.select_atoms('resname %s and not name H*'%a.lig)
    prot=u.select_atoms('not resname %s and not name H*'%a.lig)
    if len(lig)==0: raise SystemExit('FAIL: no heavy %s atoms'%a.lig)
    resinfo={}
    for at in prot:
        resinfo.setdefault(at.resindex,(at.chainID or '?',at.resid,at.resname))
    ridx=prot.resindices
    b=[int(x) for x in a.bounds.split(',')]; segs=list(zip(b[:-1],b[1:]))
    cnt={s:defaultdict(int) for s in segs}; nfr={s:0 for s in segs}
    lig0=None; rmsd=[]
    for i,ts in enumerate(u.trajectory):
        if lig0 is None: lig0=lig.positions.copy()
        rmsd.append(float(np.sqrt(((lig.positions-lig0)**2).sum(1).mean())))
        s=next((s for s in segs if s[0]<=i<s[1]),None)
        if s is None: continue
        d=distance_array(prot.positions,lig.positions)   # complex is whole+fitted -> direct distances
        reshit=np.unique(ridx[d.min(axis=1)<=a.cut])
        for r in reshit: cnt[s][r]+=1
        nfr[s]+=1
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    L=['=== CAP pose segments (cut %.1f A) ==='%a.cut,'frames: %d | CAP heavy RMSD vs frame0: min %.2f max %.2f A'
       %(len(rmsd),min(rmsd),max(rmsd)),'']
    # per-segment mean RMSD + mean #contacts + top contacts
    for s in segs:
        seg_r=rmsd[s[0]:s[1]]
        top=sorted(((cnt[s][r]/max(nfr[s],1),resinfo[r]) for r in cnt[s]),reverse=True)
        meanN=sum(cnt[s].values())/max(nfr[s],1)
        L.append('--- frames %d-%d (%d) | CAP RMSD mean %.2f A | mean contacts/frame %.1f ---'
                 %(s[0],s[1],nfr[s],float(np.mean(seg_r)) if seg_r else float('nan'),meanN))
        for frac,(ch,rid,rn) in top[:14]:
            if frac<0.25: break
            L.append('    %s:%-3s%-5d  %4.0f%%'%(ch,rn,rid,100*frac))
        L.append('')
    # RMSD trace (every 10th frame) for a quick look
    L.append('CAP RMSD trace (every 10th frame):')
    L.append(' '.join('%d:%.1f'%(i,rmsd[i]) for i in range(0,len(rmsd),10)))
    txt='\n'.join(L)+'\n'
    (out/'pose_segments.txt').write_text(txt)
    np.savetxt(out/'cap_rmsd.dat',np.c_[np.arange(len(rmsd)),rmsd],fmt='%d %.3f',header='frame rmsd_A')
    print(txt,flush=True); print('written -> %s'%out,flush=True)

if __name__=='__main__': main()
