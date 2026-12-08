#!/usr/bin/env python3
"""Run the lesion trio (apo + Ro + charged-Go, all at frame 162) AFTER the 6-system campaign, then score.

Tests whether a ligand's cationic arm holds Asp408 and restores the interface the DIRECT way --
Ro (amidino-thiouronium, dock says arm reaches 96/100 frames) vs Go (dimethylaminopropyl, 8/100).
One shared apo is the matched reference for both: ddG = holo - apo.

Order: apo_LESION_162 (control, runs first so it's ready) -> Ro_LESION_162 -> Go_LESION_162.
Each holo auto-scores in the background vs the apo as the GPU moves on. Partner relaunched at the end.

Waits on the campaign controller's NUMERIC pid (os.kill(pid,0)) -- NOT a pgrep name match, so it
cannot self-match/deadlock. Reuses the validated pause/run/relaunch machinery from run_campaign_queue.py.

    # DRY-RUN (resolve builds, check campaign pid alive) -- run from eboczko/scripts:
    /home/rad/miniconda3/envs/md_tools/bin/python3 run_lesion_md.py --after-pid 652174

    # ARM it (detached):
    setsid nohup /home/rad/miniconda3/envs/md_tools/bin/python3 -u run_lesion_md.py \
        --after-pid 652174 --execute \
        > ~/Desktop/claude_out/lesion_md_$(date +%Y%m%d_%H%M%S).log 2>&1 &
"""
import argparse, datetime, os, subprocess, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_campaign_queue as C   # validated: teardown_partner, relaunch_partner, run_stage, STAGES, latest, ...

APO_NAME = 'apo_LESION_162'
# (build name, score ligand resname, n ligand atoms)
QUEUE = [(APO_NAME, None),
         ('Ro_LESION_162', dict(lig='R31', nlig=57)),
         ('Go_LESION_162', dict(lig='GOP', nlig=60))]

def pid_alive(pid):
    try: os.kill(pid, 0)
    except ProcessLookupError: return False
    except PermissionError: return True
    return True

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--after-pid', type=int, required=True, help='campaign controller pid to wait for')
    ap.add_argument('--execute', action='store_true')
    a = ap.parse_args()

    preps = {}
    for name, _ in QUEUE:
        d = C.latest(name); C.need(d, 'no build for %s' % name)
        preps[name] = d/'prep'; C.need((preps[name]/'em.tpr').exists(), '%s em.tpr missing' % name)
    apo_prep = preps[APO_NAME]
    print('lesion trio (run after campaign pid %d):' % a.after_pid, flush=True)
    for name, sc in QUEUE:
        role = 'apo control' if sc is None else 'holo %s vs apo' % sc['lig']
        print('  %-16s %-18s [%s]' % (name, role, preps[name]), flush=True)
    print('  stages each: %s' % '/'.join(s[0] for s in C.STAGES), flush=True)
    print('  campaign pid %d currently alive: %s' % (a.after_pid, pid_alive(a.after_pid)), flush=True)

    if not a.execute:
        print('\nDRY-RUN. Re-run with --execute (detached) to arm.', flush=True); return

    C.OUTROOT.mkdir(exist_ok=True)
    print('\nwaiting for campaign pid %d to exit...' % a.after_pid, flush=True)
    while pid_alive(a.after_pid):
        time.sleep(60)
    print('campaign pid %d gone (%s); settling 120s for partner relaunch...'
          % (a.after_pid, datetime.datetime.now().strftime('%H:%M:%S')), flush=True)
    time.sleep(120)

    qenv = C.teardown_partner()          # self-guards: aborts if partner isn't the sole GPU job
    scorers = []
    try:
        for name, sc in QUEUE:
            prep = preps[name]; print('\n===== %s =====' % name, flush=True)
            for i, (st, n, fc) in enumerate(C.STAGES):
                prev = C.STAGES[i-1][0] if i else 'start'
                if (prep/(st+'.log')).exists() and (prep/(st+'.gro')).exists():
                    print('  %s/%s done, skip' % (name, st), flush=True); continue
                C.run_stage(prep, st, n, fc, prev); print('  %s/%s complete' % (name, st), flush=True)
            (prep/'SYSTEM_COMPLETE').write_text('done\n')
            if sc is not None:
                if not (apo_prep/'md_100ns.gro').exists():
                    print('  !! apo not finished -- scoring %s deferred' % name, flush=True); continue
                od = C.OUTROOT/('score_%s_%s' % (name, datetime.datetime.now().strftime('%H%M%S')))
                cmd = [C.PY, C.SCORER, '--holo-prep', str(prep), '--apo-prep', str(apo_prep),
                       '--lig', sc['lig'], '--nlig', str(sc['nlig']), '--label', name, '--out', str(od)]
                p = subprocess.Popen(cmd, stdout=open(C.OUTROOT/('score_%s.log' % name), 'w'),
                                     stderr=subprocess.STDOUT, start_new_session=True)
                scorers.append((name, p, od)); print('  scoring launched (bg) -> %s' % od, flush=True)
        print('\nLesion trio productions COMPLETE.', flush=True)
    finally:
        print('\n--- relaunch partner (finally) ---', flush=True); C.relaunch_partner(qenv)

    print('\nwaiting for %d scorers...' % len(scorers), flush=True)
    for name, p, od in scorers:
        p.wait(); v = od/'VERDICT.txt'
        print('\n--- %s ---\n%s' % (name, v.read_text() if v.exists() else 'no VERDICT -- see score log'), flush=True)
    print('\nDONE. Lesion trio complete; verdicts in %s' % C.OUTROOT, flush=True)

if __name__ == '__main__':
    main()
