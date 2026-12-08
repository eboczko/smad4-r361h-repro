#!/usr/bin/env python3
"""Build matched same-start APO controls at specified ensemble frames, for scoring the lesion-screen
holos (ens2=frame126, ens5=frame153). Identical build path to build_lesion_ens_screen (extract the gmx
protein at the frame, align to the ensemble frame_chained, solvate/ionize/equilibrate) but with NO
ligand — so the ONLY difference from the holo is the ligand. 20 ns stages (match the screen). GPU-free.

  /home/rad/miniforge3/envs/vina/bin/python3 build_lesion_apo_20261027.py --frames 126000,153000
"""
import argparse, sys
from pathlib import Path
SCRIPTS=Path('/home/rad/Desktop/eboczko/scripts'); sys.path.insert(0,str(SCRIPTS))
import build_campaign_20261024 as B

B_LES=set(range(345,435)); A_LES=set(range(400,420))
B.POCKET['LESION_WIDE']={'B':set(B_LES),'A':set(A_LES)}
B.SIGCHK['LESION_WIDE']=lambda near: True
B.STAGES=[('em',50000,1000),('nvt',100000,1000),('npt',250000,1000),('npt_weak',250000,100),('md_20ns',10000000,0)]
APOROOT=B.P3/'07_ligand_md'/'lesion_apo_20261027'

def ens_dir():
    ds=sorted((B.P3/'06_docking').glob('23_lesion_ensemble_dock_*'))
    ds=[d for d in ds if (d/'frames').is_dir()]
    if not ds: raise SystemExit('FAIL: no 23_lesion_ensemble_dock_*/frames')
    return ds[-1]

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--frames',required=True); a=ap.parse_args()
    ens=ens_dir(); frames=[int(x) for x in a.frames.split(',')]
    print('ensemble: %s'%ens,flush=True)
    for fp in frames:
        fc=ens/'frames'/('f_%06d'%fp)/'frame_chained.pdb'
        if not fc.exists(): raise SystemExit('FAIL: no frame_chained for %d (%s)'%(fp,fc))
        work=APOROOT/('apo_%dns'%(fp//1000))
        if (work/'prep'/'em.tpr').exists(): print('%s already built, skip'%work.name,flush=True); continue
        work.mkdir(parents=True,exist_ok=True)
        print('\n=== build apo frame %dns ==='%(fp//1000),flush=True)
        cfg=dict(lig=None, site='LESION_WIDE', fr=fp//1000)
        B.make_shared(work, None); B.DUMP_PS=fp
        prot=B.extract_align(work, fc)
        nsol=B.write_complex(work, prot, cfg)      # cfg has no 'lig' -> apo (protein only)
        B.prep(work, cfg, nsol)
    print('\nAPO BUILDS DONE under %s'%APOROOT,flush=True)
    print('>>> verify each printed "em.tpr OK" (solute 9676); then arm run_lesion_apo_score_20261027.py',flush=True)

if __name__=='__main__': main()
