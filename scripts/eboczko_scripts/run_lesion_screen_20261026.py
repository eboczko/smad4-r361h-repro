#!/usr/bin/env python3
"""Run the 5 lesion-pose-screen systems (20 ns each) AFTER the current long GPU job exits, then run the
generalized cross-lesion BRIDGE persistence on each. Tests whether ANY top-scoring Ro lesion pose
sustains a B<->A bridge across the lesion in MD (arm-filter dropped).

Reuses run_campaign_queue (teardown/relaunch partner, run_stage) exactly as run_lesion_md did. Waits on
a NUMERIC pid (os.kill(pid,0)) so it cannot self-match/deadlock. Build first with
build_lesion_screen_20261026.py --build (em.tpr must exist for each).

    # DRY-RUN (resolve the 5 builds, check pid alive):
    /home/rad/miniconda3/envs/md_tools/bin/python3 run_lesion_screen_20261026.py --after-pid 2591563

    # ARM it (detached) once the lesion trio (Go) is the job you're waiting on:
    setsid nohup /home/rad/miniconda3/envs/md_tools/bin/python3 -u run_lesion_screen_20261026.py \
        --after-pid 2591563 --execute \
        > ~/Desktop/claude_out/lesion_screen_$(date +%Y%m%d_%H%M%S).log 2>&1 &
"""
import argparse, datetime, json, os, subprocess, sys, time
from pathlib import Path
SCRIPTS = Path('/home/rad/Desktop/eboczko/scripts')
sys.path.insert(0, str(SCRIPTS))
import run_campaign_queue as C

MD_PY  = '/home/rad/miniconda3/envs/md_tools/bin/python3'
BRIDGE = SCRIPTS/'lesion_bridge_persistence_20261026.py'
LIGMD  = Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md')
STAGES = [('em',50000,1000),('nvt',100000,1000),('npt',250000,1000),('npt_weak',250000,100),('md_20ns',10000000,0)]

def pid_alive(pid):
    try: os.kill(pid,0)
    except ProcessLookupError: return False
    except PermissionError: return True
    return True

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--after-pid', type=int, required=True)
    ap.add_argument('--screen-dir', default='lesion_ens_screen_20261026',
                    help='screen build dir under 07_ligand_md (default: the ensemble screen)')
    ap.add_argument('--execute', action='store_true')
    a=ap.parse_args()
    SCREEN=LIGMD/a.screen_dir; MANIFEST=SCREEN/'screen_manifest.json'
    C.need(MANIFEST.exists(), 'no manifest in %s — run the matching build --select then --build first'%SCREEN)
    man=json.loads(MANIFEST.read_text()); picks=man['picks']; ligres=man.get('ligand_resname','R31')
    preps=[]
    for p in picks:
        prep=SCREEN/p['tag']/'prep'; C.need((prep/'em.tpr').exists(), '%s em.tpr missing (build it)'%p['tag'])
        preps.append((p['tag'], prep))
    print('lesion pose screen — %d systems, 20 ns each (after pid %d):'%(len(preps),a.after_pid), flush=True)
    for tag,prep in preps: print('  %-20s [%s]'%(tag,prep), flush=True)
    print('  stages: %s'%'/'.join(s[0] for s in STAGES), flush=True)
    print('  wait-pid %d alive: %s'%(a.after_pid, pid_alive(a.after_pid)), flush=True)
    if not a.execute:
        print('\nDRY-RUN. Re-run with --execute (detached) to arm.', flush=True); return

    C.OUTROOT.mkdir(exist_ok=True)
    print('\nwaiting for pid %d to exit...'%a.after_pid, flush=True)
    while pid_alive(a.after_pid): time.sleep(60)
    print('pid %d gone (%s); settling 120s...'%(a.after_pid, datetime.datetime.now().strftime('%H:%M:%S')), flush=True)
    time.sleep(120)

    qenv=C.teardown_partner()          # pauses the partner (self-guards if it isn't the sole GPU job)
    analyses=[]
    try:
        for tag,prep in preps:
            print('\n===== %s ====='%tag, flush=True)
            for i,(st,n,fc) in enumerate(STAGES):
                prev = STAGES[i-1][0] if i else 'start'
                if (prep/(st+'.log')).exists() and (prep/(st+'.gro')).exists():
                    print('  %s/%s done, skip'%(tag,st), flush=True); continue
                C.run_stage(prep, st, n, fc, prev); print('  %s/%s complete'%(tag,st), flush=True)
            (prep/'SYSTEM_COMPLETE').write_text('done\n')
            od=C.OUTROOT/('bridge_%s'%tag)
            cmd=[MD_PY,'-u',str(BRIDGE),'--prep',str(prep),'--lig',ligres,'--out',str(od)]
            pr=subprocess.Popen(cmd, stdout=open(C.OUTROOT/('bridge_%s.log'%tag),'w'),
                                stderr=subprocess.STDOUT, start_new_session=True)
            analyses.append((tag,pr,od)); print('  bridge-persistence launched (bg) -> %s'%od, flush=True)
        print('\nAll %d screen productions COMPLETE.'%len(preps), flush=True)
    finally:
        print('\n--- relaunch partner (finally) ---', flush=True); C.relaunch_partner(qenv)

    print('\nwaiting for %d bridge analyses...'%len(analyses), flush=True)
    for tag,pr,od in analyses:
        pr.wait(); v=od/'bridge_persistence.txt'
        print('\n--- %s ---\n%s'%(tag, v.read_text() if v.exists() else 'no output — see log'), flush=True)
    print('\nDONE. Screen verdicts in %s'%C.OUTROOT, flush=True)

if __name__=='__main__': main()
