#!/usr/bin/env python3
"""Overnight matched-apo controls + preliminary scoring for the Ro lesion-screen HOLDERS.

Serialization model (ONE GPU job at a time, enforced two ways):
  1. Wait on the Go screen CONTROLLER pid (run_lesion_screen), not a stage mdrun. The controller runs
     all remaining Go poses, then relaunches the partner (KRAS) in its finally.
  2. After the controller exits, wait for KRAS to reappear as the sole GPU job, then pause it with
     teardown_partner (self-guards that KRAS is the only GPU job). Run the four apos on the freed card
     via the campaign run_stage, score each Ro holo vs its apo over 5-20 ns, then relaunch_partner.
  3. HARD GUARD: before every apo stage, refuse to launch mdrun while ANY gmx compute proc is on the GPU.

Holo dirs resolved by frame (one Ro pose per frame).

  DRY-RUN:  /home/rad/miniconda3/envs/md_tools/bin/python3 run_lesion_apo_score_20261027.py --after-pid <GO_CONTROLLER_pid>
  ARM:      setsid nohup /home/rad/miniconda3/envs/md_tools/bin/python3 -u run_lesion_apo_score_20261027.py \
              --after-pid <GO_CONTROLLER_pid> --execute </dev/null \
              > ~/Desktop/claude_out/apo_score_$(date +%Y%m%d_%H%M%S).log 2>&1 & disown
"""
import argparse, datetime, os, subprocess, sys, time
from pathlib import Path
SCRIPTS=Path('/home/rad/Desktop/eboczko/scripts'); sys.path.insert(0,str(SCRIPTS))
import run_campaign_queue as C
MD_PY='/home/rad/miniconda3/envs/md_tools/bin/python3'
SCORER=str(SCRIPTS/'score_pair_win_20261027.py')
LIGMD=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md')
APOROOT=LIGMD/'lesion_apo_20261027'; SCREEN=LIGMD/'lesion_ens_screen_20261026'
STAGES=[('em',50000,1000),('nvt',100000,1000),('npt',250000,1000),('npt_weak',250000,100),('md_20ns',10000000,0)]
PAIRS=[('apo_126ns',126,'ens2_126'),('apo_153ns',153,'ens5_153'),
       ('apo_156ns',156,'ens1_156'),('apo_150ns',150,'ens3_150')]
LIG='R31'; NLIG=57; WIN_B,WIN_E='5000','20000'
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
        print('  [preflight %s] GPU busy with gmx %s; waiting 30s'%(tag,g),flush=True); time.sleep(30)

def resolve_holo(frame):
    hits=sorted(h for h in SCREEN.glob('ens*_%d000ns_m*'%frame) if h.is_dir() and (h/'prep').is_dir())
    C.need(len(hits)==1,'frame %d -> %d holo dirs (%s)'%(frame,len(hits),[h.name for h in hits]))
    return hits[0]/'prep'

def relaunch_manual():
    plog=C.OUTROOT/('partner_relaunch_%s.log'%datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
    qp=subprocess.Popen(['bash',PARTNER_SH],cwd=str(PARTNER_DIR),env=dict(os.environ,GMX=C.GMX),
                        stdout=open(plog,'w'),stderr=subprocess.STDOUT,start_new_session=True)
    time.sleep(45); print('relaunched partner (manual) pid %d; log %s; GPU %s'%(qp.pid,plog,gpu_gmx()),flush=True)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--after-pid',type=int,required=True); ap.add_argument('--execute',action='store_true'); ap.add_argument('--only',default='')
    a=ap.parse_args()
    items=[]
    for apon,frame,lab in [p for p in PAIRS if (not a.only or p[0] in a.only.split(','))]:
        apr=APOROOT/apon/'prep'; hpr=resolve_holo(frame)
        C.need((apr/'em.tpr').exists(),'%s em.tpr missing (build apo first)'%apon)
        C.need((hpr/'md_20ns.tpr').exists(),'%s holo md_20ns.tpr missing (%s)'%(lab,hpr))
        items.append((apon,apr,hpr,lab))
    print('apo+score (after Go controller pid %d):'%a.after_pid,flush=True)
    for apon,apr,hpr,lab in items: print('  %-10s apo[%s]  holo[%s]'%(lab,apon,hpr.parent.name),flush=True)
    print('  wait-pid %d alive: %s | GPU now: %s'%(a.after_pid,pid_alive(a.after_pid),gpu_gmx()),flush=True)
    if not a.execute:
        print('\nDRY-RUN. Re-run with --execute to arm.',flush=True); return
    C.OUTROOT.mkdir(exist_ok=True)
    print('\nwaiting for Go controller pid %d to exit...'%a.after_pid,flush=True)
    while pid_alive(a.after_pid): time.sleep(60)
    print('controller gone (%s); settling 120s...'%datetime.datetime.now().strftime('%H:%M:%S'),flush=True); time.sleep(120)
    qenv=None; t0=time.time()
    print('waiting up to 10 min for partner (KRAS) to reappear as sole GPU job...',flush=True)
    while time.time()-t0 < 600:
        g=gpu_gmx()
        if len(g)==1:
            print('KRAS up (gmx %s); pausing via teardown_partner'%g,flush=True); qenv=C.teardown_partner(); break
        if len(g)>=2:
            print('unexpected %d gmx GPU jobs %s; waiting'%(len(g),g),flush=True)
        time.sleep(30)
    if qenv is None: print('KRAS absent after 10 min; GPU free — proceeding without teardown',flush=True)
    done=[]
    try:
        for apon,apr,hpr,lab in items:
            print('\n===== apo %s (%s) ====='%(apon,datetime.datetime.now().strftime('%H:%M:%S')),flush=True)
            try:
                for i,(st,n,fc) in enumerate(STAGES):
                    prev=STAGES[i-1][0] if i else 'start'
                    if (apr/(st+'.gro')).exists():
                        print('  %s/%s done, skip'%(apon,st),flush=True); continue
                    wait_gpu_free('%s/%s'%(apon,st))
                    C.run_stage(apr,st,n,fc,prev); print('  %s/%s complete'%(apon,st),flush=True)
                (apr/'SYSTEM_COMPLETE').write_text('done\n'); done.append((apon,apr,hpr,lab))
            except Exception as e:
                print('  *** apo %s FAILED: %s (continuing)'%(apon,e),flush=True)
        print('\napos COMPLETE: %s'%[d[0] for d in done],flush=True)
        for apon,apr,hpr,lab in done:
            od=C.OUTROOT/('prelim_%s'%lab)
            cmd=[MD_PY,SCORER,'--holo-prep',str(hpr),'--apo-prep',str(apr),
                 '--holo-traj-base','md_20ns','--apo-traj-base','md_20ns','--win-b',WIN_B,'--win-e',WIN_E,
                 '--lig',LIG,'--nlig',str(NLIG),'--label',lab+'_prelim','--out',str(od)]
            print('\n=== scoring %s (5-20 ns) ==='%lab,flush=True)
            subprocess.run(cmd,stdout=open(C.OUTROOT/('prelim_%s.log'%lab),'w'),stderr=subprocess.STDOUT)
            v=od/'VERDICT.txt'; print(v.read_text() if v.exists() else 'no verdict — see prelim_%s.log'%lab,flush=True)
    finally:
        print('\n--- relaunch partner (KRAS) ---',flush=True)
        try:
            if qenv is not None: C.relaunch_partner(qenv)
            else: relaunch_manual()
        except Exception as e:
            print('*** PARTNER RELAUNCH FAILED: %s\n*** manually: cd %s && bash %s'%(e,PARTNER_DIR,PARTNER_SH),flush=True)
    print('\nDONE (%s). verdicts in %s'%(datetime.datetime.now().strftime('%H:%M:%S'),C.OUTROOT),flush=True)

if __name__=='__main__': main()
