#!/usr/bin/env python3
"""Run the Ro-lesion matched pair (holo + apo) AFTER the 6-system campaign finishes, then score.

Waits on the campaign controller's NUMERIC pid (os.kill(pid,0)) -- NOT a pgrep name match, so it
cannot self-match and deadlock the way the earlier wrapper did. Reuses the validated pause/run/
relaunch machinery from run_campaign_queue.py (same partner teardown, same STAGES, same scorer).

    # DRY-RUN (resolve builds, check campaign pid alive) -- run from eboczko/scripts:
    /home/rad/miniconda3/envs/md_tools/bin/python3 run_ro_lesion_pair.py --after-pid 652174

    # ARM it (detached): waits for the campaign to end, then runs Ro-lesion holo+apo + scoring:
    setsid nohup /home/rad/miniconda3/envs/md_tools/bin/python3 -u run_ro_lesion_pair.py \
        --after-pid 652174 --execute \
        > ~/Desktop/claude_out/ro_lesion_$(date +%Y%m%d_%H%M%S).log 2>&1 &
"""
import argparse, datetime, os, subprocess, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_campaign_queue as C   # validated: teardown_partner, relaunch_partner, run_stage, STAGES, latest, ...

HOLO_NAME, APO_NAME = 'Ro_LESION_162', 'apo_LESION_162'
LIG, NLIG = 'R31', 57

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

    holo = C.latest(HOLO_NAME); apo = C.latest(APO_NAME)
    C.need(holo, 'no build for %s' % HOLO_NAME); C.need(apo, 'no build for %s' % APO_NAME)
    hp, app = holo/'prep', apo/'prep'
    C.need((hp/'em.tpr').exists(), '%s em.tpr missing' % HOLO_NAME)
    C.need((app/'em.tpr').exists(), '%s em.tpr missing' % APO_NAME)
    print('Ro-lesion pair:', flush=True)
    print('  holo = %s' % hp, flush=True)
    print('  apo  = %s' % app, flush=True)
    print('  will wait for campaign pid %d, then: pause partner -> holo[%s] -> apo -> relaunch -> score'
          % (a.after_pid, '/'.join(s[0] for s in C.STAGES)), flush=True)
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
    try:
        for name, prep in ((HOLO_NAME, hp), (APO_NAME, app)):
            print('\n===== %s =====' % name, flush=True)
            for i, (st, n, fc) in enumerate(C.STAGES):
                prev = C.STAGES[i-1][0] if i else 'start'
                if (prep/(st+'.log')).exists() and (prep/(st+'.gro')).exists():
                    print('  %s/%s done, skip' % (name, st), flush=True); continue
                C.run_stage(prep, st, n, fc, prev); print('  %s/%s complete' % (name, st), flush=True)
            (prep/'SYSTEM_COMPLETE').write_text('done\n')
        print('\nRo-lesion holo + apo COMPLETE.', flush=True)
    finally:
        print('\n--- relaunch partner (finally) ---', flush=True); C.relaunch_partner(qenv)

    od = C.OUTROOT/('score_%s_%s' % (HOLO_NAME, datetime.datetime.now().strftime('%H%M%S')))
    cmd = [C.PY, C.SCORER, '--holo-prep', str(hp), '--apo-prep', str(app),
           '--lig', LIG, '--nlig', str(NLIG), '--label', HOLO_NAME, '--out', str(od)]
    print('\nscoring: %s' % ' '.join(cmd), flush=True)
    subprocess.run(cmd, stdout=open(C.OUTROOT/('score_%s.log' % HOLO_NAME), 'w'), stderr=subprocess.STDOUT)
    v = od/'VERDICT.txt'
    print('\n' + (v.read_text() if v.exists() else 'no VERDICT written -- see score log'), flush=True)
    print('\nDONE. Ro-lesion scored -> %s' % od, flush=True)

if __name__ == '__main__':
    main()
