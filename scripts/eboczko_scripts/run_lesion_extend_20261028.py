#!/usr/bin/env python3
"""Extend the two Ro lesion RESTORERS (ens1/156, ens5/153) AND their matched apos from 20 -> 100 ns
(+80 ns each; 4 systems, 320 ns), on the GPU freed after the ens2 pass. Score each pair over the
20-100 ns window CONCURRENTLY (CPU, nice'd, OMP=1) the moment both its holo and apo reach 100 ns,
overlapping with the remaining GPU MD. Relaunch the partner (KRAS) only after all MD + scoring finish.

Extension (canonical, single-file append): convert-tpr -extend 80000 -> md_100ns.tpr, then
  mdrun -s md_100ns.tpr -cpi md_20ns.cpt -deffnm md_20ns
which APPENDS 20->100 ns into the existing md_20ns.xtc (one file, proc top unchanged). Scoring then uses
traj-base md_20ns with --win-b 20000 --win-e 100000.

ONE GPU job at a time: wait on the ens2-pass CONTROLLER pid; teardown KRAS once it is the sole GPU job;
per-MD nvidia-smi preflight. Concurrent scorers are CPU-only (gmx trjconv has no GPU compute context),
so they never trip the GPU guard.

  DRY:  /home/rad/miniconda3/envs/md_tools/bin/python3 run_lesion_extend_20261028.py --after-pid <ens2 pass pid>
  ARM:  setsid nohup /home/rad/miniconda3/envs/md_tools/bin/python3 -u run_lesion_extend_20261028.py \
          --after-pid <pid> --execute </dev/null \
          > ~/Desktop/claude_out/extend_$(date +%Y%m%d_%H%M%S).log 2>&1 & disown
"""
import argparse, datetime, os, re, subprocess, sys, time
from pathlib import Path
SCRIPTS=Path('/home/rad/Desktop/eboczko/scripts'); sys.path.insert(0,str(SCRIPTS))
import run_campaign_queue as C
MD_PY='/home/rad/miniconda3/envs/md_tools/bin/python3'
SCORER=str(SCRIPTS/'score_pair_win_20261027.py')
LIGMD=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md')
SCREEN=LIGMD/'lesion_ens_screen_20261026'; APOROOT=LIGMD/'lesion_apo_20261027'
EXTEND_PS=80000
MDFLAGS=['-ntmpi','1','-ntomp','16','-pin','on','-gpu_id','0','-nb','gpu','-pme','gpu','-cpt','15']
EXT=[('ens1_holo', SCREEN/'ens1_156000ns_m1'/'prep'),
     ('apo_156',   APOROOT/'apo_156ns'/'prep'),
     ('ens5_holo', SCREEN/'ens5_153000ns_m2'/'prep'),
     ('apo_153',   APOROOT/'apo_153ns'/'prep')]
SCORE=[('ens1_156', SCREEN/'ens1_156000ns_m1'/'prep', APOROOT/'apo_156ns'/'prep'),
       ('ens5_153', SCREEN/'ens5_153000ns_m2'/'prep', APOROOT/'apo_153ns'/'prep')]
LIG='R31'; NLIG=57
PARTNER_DIR=Path('/home/rad/Desktop/Israel_Replicates'); PARTNER_SH='run_replicates_500ns.sh'

def pid_alive(pid):
    try: os.kill(pid,0)
    except ProcessLookupError: return False
    except PermissionError: return True
    return True

def gpu_gmx():
    try:
        out=subprocess.run(['nvidia-smi','--query-compute-apps=pid,process_name','--format=csv,noheader'],
                           capture_output=True,text=True,timeout=30).stdout
    except Exception: return ['?']
    return [l.split(',')[0].strip() for l in out.splitlines() if 'gmx' in l.lower()]

def wait_gpu_free(tag=''):
    while True:
        g=gpu_gmx()
        if not g: return
        print('  [preflight %s] GPU busy with gmx %s; wait 30s'%(tag,g),flush=True); time.sleep(30)

def run(args,cwd,log):
    with open(Path(cwd)/log,'a') as f:
        subprocess.run(list(map(str,args)),cwd=str(cwd),stdout=f,stderr=subprocess.STDOUT,check=True)

def done100(prep): return (prep/'EXT100_DONE').exists()

def extend_one(name,prep):
    C.need((prep/'md_20ns.tpr').exists() and (prep/'md_20ns.cpt').exists(),'%s missing md_20ns tpr/cpt'%name)
    if done100(prep): print('  %s already at 100 ns, skip'%name,flush=True); return
    if not (prep/'md_100ns.tpr').exists():
        run([C.GMX,'convert-tpr','-s','md_20ns.tpr','-extend',str(EXTEND_PS),'-o','md_100ns.tpr'],prep,'extend_convert.log')
    wait_gpu_free(name)
    run([C.GMX,'mdrun','-s','md_100ns.tpr','-cpi','md_20ns.cpt','-deffnm','md_20ns']+MDFLAGS,prep,'md_100ns_console.log')
    log=(prep/'md_20ns.log').read_text()
    C.need(not re.search('Fatal error|Constraint error',log,re.I),'%s md error'%name)
    C.need('Finished mdrun' in log,'%s did not finish'%name)
    (prep/'EXT100_DONE').write_text('100ns %s\n'%datetime.datetime.now().isoformat())
    print('  %s -> 100 ns complete (%s)'%(name,datetime.datetime.now().strftime('%H:%M:%S')),flush=True)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--after-pid',type=int,required=True); ap.add_argument('--execute',action='store_true')
    a=ap.parse_args()
    for name,prep in EXT: C.need(prep.is_dir(),'%s prep missing (%s)'%(name,prep))
    print('extend 4 systems to 100 ns (+80 each, 320 ns), concurrent scoring, after pid %d:'%a.after_pid,flush=True)
    for name,prep in EXT: print('  %-9s %-22s [100ns done: %s]'%(name,prep.parent.name,done100(prep)),flush=True)
    print('  wait-pid %d alive: %s | GPU now: %s'%(a.after_pid,pid_alive(a.after_pid),gpu_gmx()),flush=True)
    if not a.execute: print('\nDRY-RUN. Re-run with --execute to arm.',flush=True); return
    C.OUTROOT.mkdir(exist_ok=True)
    print('\nwaiting for pid %d (ens2 pass) to exit...'%a.after_pid,flush=True)
    while pid_alive(a.after_pid): time.sleep(60)
    print('pid gone (%s); settling 120s...'%datetime.datetime.now().strftime('%H:%M:%S'),flush=True); time.sleep(120)
    qenv=None; t0=time.time()
    print('waiting up to 10 min for KRAS to reappear as sole GPU job...',flush=True)
    while time.time()-t0<600:
        g=gpu_gmx()
        if len(g)==1: print('KRAS up (%s); teardown_partner'%g,flush=True); qenv=C.teardown_partner(); break
        if len(g)>=2: print('unexpected %d gmx %s; waiting'%(len(g),g),flush=True)
        time.sleep(30)
    if qenv is None: print('KRAS absent after 10 min; GPU free, proceeding',flush=True)
    scored=set(); procs=[]
    def maybe_score():
        for lab,hpr,apr in SCORE:
            if lab in scored or not (done100(hpr) and done100(apr)): continue
            scored.add(lab); od=C.OUTROOT/('prelim100_%s'%lab)
            cmd=[MD_PY,SCORER,'--holo-prep',str(hpr),'--apo-prep',str(apr),
                 '--holo-traj-base','md_20ns','--apo-traj-base','md_20ns','--win-b','20000','--win-e','100000',
                 '--lig',LIG,'--nlig',str(NLIG),'--label',lab+'_100','--out',str(od)]
            p=subprocess.Popen(cmd,stdout=open(C.OUTROOT/('prelim100_%s.log'%lab),'w'),stderr=subprocess.STDOUT)
            procs.append((lab,od,p)); print('  >>> CONCURRENT score launched: %s (pid %d) -> %s'%(lab,p.pid,od),flush=True)
    try:
        for name,prep in EXT:
            print('\n===== extend %s (%s) ====='%(name,datetime.datetime.now().strftime('%H:%M:%S')),flush=True)
            try: extend_one(name,prep)
            except Exception as e: print('  *** %s FAILED: %s (continuing)'%(name,e),flush=True)
            maybe_score()
        print('\nall MD done; waiting on concurrent scorers...',flush=True)
        for lab,od,p in procs:
            p.wait(); v=od/'VERDICT.txt'
            print('\n[%s]\n%s'%(lab, v.read_text() if v.exists() else 'no verdict — see prelim100_%s.log'%lab),flush=True)
    finally:
        print('\n--- relaunch partner (KRAS) ---',flush=True)
        try:
            if qenv is not None: C.relaunch_partner(qenv)
            else:
                plog=C.OUTROOT/('partner_relaunch_%s.log'%datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
                subprocess.Popen(['bash',PARTNER_SH],cwd=str(PARTNER_DIR),env=dict(os.environ,GMX=C.GMX),stdout=open(plog,'w'),stderr=subprocess.STDOUT,start_new_session=True)
                print('relaunched partner (manual); log %s'%plog,flush=True)
        except Exception as e:
            print('*** PARTNER RELAUNCH FAILED: %s\n*** manually: cd %s && bash %s'%(e,PARTNER_DIR,PARTNER_SH),flush=True)
    print('\nDONE (%s). 100 ns verdicts in %s (prelim100_*)'%(datetime.datetime.now().strftime('%H:%M:%S'),C.OUTROOT),flush=True)

if __name__=='__main__': main()
