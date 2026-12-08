#!/usr/bin/env python3
"""Extend several matched systems and score each pair over a fresh late window, concurrently.
This run: Ro@S2 holo+apo 100->200 ns (score 100-200) and ens2 lesion holo+apo 20->100 ns (score 20-100).
ONE GPU job at a time: optional wait on a pid, teardown/relaunch the partner, nvidia-smi preflight before
each mdrun. CPU scoring overlaps the next MD. Extension = convert-tpr -extend -> <base>_extN.tpr, then
mdrun -s <base>_extN.tpr -cpi <base>.cpt -deffnm <base> (APPENDS into the existing single <base>.xtc).

  DRY:  .../md_tools/bin/python3 run_extend_multi_20261101.py            # (no pid -> start immediately)
  ARM:  setsid nohup .../md_tools/bin/python3 -u run_extend_multi_20261101.py --execute </dev/null \
          > ~/Desktop/claude_out/extmulti_$(date +%Y%m%d_%H%M%S).log 2>&1 & disown
  (add --after-pid <pid> to wait for a job to finish before starting)
"""
import argparse, datetime, os, re, subprocess, sys, time
from pathlib import Path
SCRIPTS=Path('/home/rad/Desktop/eboczko/scripts'); sys.path.insert(0,str(SCRIPTS))
import run_campaign_queue as C
MD_PY='/home/rad/miniconda3/envs/md_tools/bin/python3'
SCORER=str(SCRIPTS/'score_pair_win_20261027.py')
P3=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md')
MDFLAGS=['-ntmpi','1','-ntomp','16','-pin','on','-gpu_id','0','-nb','gpu','-pme','gpu','-cpt','15']

RO_S2_HOLO=P3/'campaign_builds/Ro_S2_142_20261021_174412/prep'
S2_APO    =P3/'GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep'
ENS2_HOLO =P3/'lesion_ens_screen_20261026/ens2_126000ns_m1/prep'
APO_126   =P3/'lesion_apo_20261027/apo_126ns/prep'

SYS=[('Ro_S2_holo',RO_S2_HOLO,'md_100ns',100000),
     ('S2_apo',    S2_APO,    'md_100ns',100000),
     ('ens2_holo', ENS2_HOLO, 'md_20ns', 80000),
     ('apo_126',   APO_126,   'md_20ns', 80000)]
SCORE=[('Ro_S2_200', RO_S2_HOLO, S2_APO, 'md_100ns','100000','200000'),
       ('ens2_126',  ENS2_HOLO,  APO_126,'md_20ns', '20000','100000')]
LIG='R31'; NLIG=57
PARTNER_DIR=Path('/home/rad/Desktop/Israel_Replicates'); PARTNER_SH='run_replicates_500ns.sh'

def pid_alive(pid):
    try: os.kill(pid,0)
    except ProcessLookupError: return False
    except PermissionError: return True
    return True

def gpu_gmx():
    try:
        out=subprocess.run(['nvidia-smi','--query-compute-apps=pid,process_name','--format=csv,noheader'],capture_output=True,text=True,timeout=30).stdout
    except Exception: return ['?']
    return [l.split(',')[0].strip() for l in out.splitlines() if 'gmx' in l.lower()]

def wait_gpu_free(tag=''):
    while True:
        g=gpu_gmx()
        if not g: return
        print('  [preflight %s] GPU busy %s; wait 30s'%(tag,g),flush=True); time.sleep(30)

def run(args,cwd,log):
    with open(Path(cwd)/log,'a') as f:
        subprocess.run(list(map(str,args)),cwd=str(cwd),stdout=f,stderr=subprocess.STDOUT,check=True)

def marker(prep,base,ext): return prep/('EXTENDED_%s_%d'%(base,ext))

def extend_one(name,prep,base,ext):
    C.need((prep/(base+'.tpr')).exists() and (prep/(base+'.cpt')).exists(),'%s missing %s tpr/cpt'%(name,base))
    if marker(prep,base,ext).exists(): print('  %s already extended, skip'%name,flush=True); return
    ext_tpr=base+'_ext%d.tpr'%ext
    if not (prep/ext_tpr).exists():
        run([C.GMX,'convert-tpr','-s',base+'.tpr','-extend',str(ext),'-o',ext_tpr],prep,'extend_convert.log')
    wait_gpu_free(name)
    run([C.GMX,'mdrun','-s',ext_tpr,'-cpi',base+'.cpt','-deffnm',base]+MDFLAGS,prep,base+'_ext_console.log')
    log=(prep/(base+'.log')).read_text()
    C.need(not re.search('Fatal error|Constraint error',log,re.I),'%s md error'%name)
    C.need('Finished mdrun' in log,'%s did not finish'%name)
    marker(prep,base,ext).write_text('done %s\n'%datetime.datetime.now().isoformat())
    print('  %s extended (+%d ps) complete (%s)'%(name,ext,datetime.datetime.now().strftime('%H:%M:%S')),flush=True)

def done_mark(prep):
    return any(marker(p,b,e).exists() for n,p,b,e in SYS if p==prep)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--after-pid',type=int,default=0); ap.add_argument('--execute',action='store_true')
    a=ap.parse_args()
    for name,prep,base,ext in SYS: C.need(prep.is_dir(),'%s prep missing (%s)'%(name,prep))
    print('extend %d systems + score %d pairs (after pid %s):'%(len(SYS),len(SCORE),a.after_pid or 'none'),flush=True)
    for name,prep,base,ext in SYS: print('  %-11s base=%-8s +%-7dps  done:%s  %s'%(name,base,ext,marker(prep,base,ext).exists(),prep),flush=True)
    print('  GPU now: %s'%gpu_gmx(),flush=True)
    if a.after_pid: print('  wait-pid %d alive: %s'%(a.after_pid,pid_alive(a.after_pid)),flush=True)
    if not a.execute: print('\nDRY-RUN. --execute to arm.',flush=True); return
    C.OUTROOT.mkdir(exist_ok=True)
    if a.after_pid:
        print('\nwaiting for pid %d...'%a.after_pid,flush=True)
        while pid_alive(a.after_pid): time.sleep(60)
        print('pid gone (%s); settle 120s'%datetime.datetime.now().strftime('%H:%M:%S'),flush=True); time.sleep(120)
    qenv=None; t0=time.time()
    print('waiting up to 10 min for partner to be sole GPU job...',flush=True)
    while time.time()-t0<600:
        g=gpu_gmx()
        if len(g)==1: print('partner up (%s); teardown_partner'%g,flush=True); qenv=C.teardown_partner(); break
        if len(g)==0: print('GPU already free; proceeding without teardown',flush=True); break
        if len(g)>=2: print('unexpected %d gmx %s; waiting'%(len(g),g),flush=True)
        time.sleep(30)
    procs=[]
    def maybe_score():
        launched=[p[0] for p in procs]
        for lab,hpr,apr,base,wb,we in SCORE:
            if lab in launched or not (done_mark(hpr) and done_mark(apr)): continue
            od=C.OUTROOT/('prelim_ext_%s'%lab)
            cmd=[MD_PY,SCORER,'--holo-prep',str(hpr),'--apo-prep',str(apr),'--holo-traj-base',base,
                 '--apo-traj-base',base,'--win-b',wb,'--win-e',we,'--lig',LIG,'--nlig',str(NLIG),
                 '--label',lab,'--out',str(od)]
            p=subprocess.Popen(cmd,stdout=open(C.OUTROOT/('prelim_ext_%s.log'%lab),'w'),stderr=subprocess.STDOUT)
            procs.append((lab,od,p)); print('  >>> CONCURRENT score %s (pid %d) -> %s'%(lab,p.pid,od),flush=True)
    try:
        for name,prep,base,ext in SYS:
            print('\n===== extend %s (%s) ====='%(name,datetime.datetime.now().strftime('%H:%M:%S')),flush=True)
            try: extend_one(name,prep,base,ext)
            except Exception as e: print('  *** %s FAILED: %s (continuing)'%(name,e),flush=True)
            maybe_score()
        print('\nall MD done; waiting on concurrent scorers...',flush=True)
        for lab,od,p in procs:
            p.wait(); v=od/'VERDICT.txt'
            print('\n[%s]\n%s'%(lab, v.read_text() if v.exists() else 'see prelim_ext_%s.log'%lab),flush=True)
    finally:
        print('\n--- relaunch partner ---',flush=True)
        try:
            if qenv is not None: C.relaunch_partner(qenv)
            else:
                plog=C.OUTROOT/('partner_relaunch_%s.log'%datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
                subprocess.Popen(['bash',PARTNER_SH],cwd=str(PARTNER_DIR),env=dict(os.environ,GMX=C.GMX),stdout=open(plog,'w'),stderr=subprocess.STDOUT,start_new_session=True)
                print('relaunched partner (manual); %s'%plog,flush=True)
        except Exception as e: print('*** PARTNER RELAUNCH FAILED: %s -- manual: cd %s && bash %s'%(e,PARTNER_DIR,PARTNER_SH),flush=True)
    print('\nDONE (%s). verdicts in %s (prelim_ext_*)'%(datetime.datetime.now().strftime('%H:%M:%S'),C.OUTROOT),flush=True)

if __name__=='__main__': main()
