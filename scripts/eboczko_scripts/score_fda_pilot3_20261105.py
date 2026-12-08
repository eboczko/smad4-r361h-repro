#!/usr/bin/env python3
# Waits for each FDA holo's PILOT_MD_DONE, then launches a detached protein_B_vs_AC ddG vs the S2 apo.
import time, subprocess
from pathlib import Path
SCR='/home/rad/Desktop/eboczko/scripts/score_pair_win_20261027.py'
PY='/home/rad/miniconda3/envs/md_tools/bin/python3'
ROOT=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md')
CB=ROOT/'campaign_builds'
APO=str(sorted((ROOT/'GO_6983_alternatives').glob('cluster_003_S2_142ns_build_*/apo/prep'))[0])
OUT=Path('/home/rad/Desktop/claude_out'); OUT.mkdir(exist_ok=True)
JOBS=[("IMT_S2_142","IMT",68),("SOR_S2_142","SOR",48),("BIL_S2_142","BIL",71)]
def newest(key):
    ds=sorted(CB.glob(key+'_*'), key=lambda p:p.stat().st_mtime, reverse=True); return ds[0] if ds else None
def launch(prep,lig,nlig,label):
    out=OUT/('fda_%s'%label); log=OUT/('fda_%s_score.log'%label)
    cmd=[PY,SCR,'--holo-prep',str(prep),'--apo-prep',APO,'--lig',lig,'--nlig',str(nlig),
         '--holo-traj-base','md_50ns','--apo-traj-base','md_100ns',
         '--win-b','20000','--win-e','50000','--dt','100','--label',label,'--out',str(out)]
    full='setsid nohup '+' '.join(cmd)+' </dev/null >%s 2>&1 & disown'%log
    subprocess.Popen(['bash','-lc',full]); print('launched scorer %s -> %s'%(label,log),flush=True)
def main():
    print('apo baseline:',APO,flush=True)
    done=set()
    while len(done)<len(JOBS):
        for key,lig,nl in JOBS:
            if key in done: continue
            d=newest(key)
            if d and (d/'prep'/'PILOT_MD_DONE').exists() and (d/'prep'/'md_50ns.xtc').exists():
                launch(d/'prep',lig,nl,key); done.add(key)
        time.sleep(120)
    print('all scorers launched',flush=True)
if __name__=='__main__': main()
