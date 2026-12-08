#!/usr/bin/env python3
"""Native-seed HOLD TEST: run holo(Ro@S2) + matched apo (both native-interface-seeded) em->md_50ns,
ONE GPU job at a time, after the ens2 extension frees the card; pause/resume KRAS; MM/GBSA ddG 20-100ns."""
import argparse, datetime, glob, os, subprocess, sys, time
from pathlib import Path
SCRIPTS=Path('/home/rad/Desktop/eboczko/scripts'); sys.path.insert(0,str(SCRIPTS))
import run_campaign_queue as C
MD_PY='/home/rad/miniconda3/envs/md_tools/bin/python3'
SCORER=str(SCRIPTS/'score_pair_win_20261027.py')
CB=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds')
STAGES=[('em',50000,1000),('nvt',100000,1000),('npt',250000,1000),('npt_weak',250000,100),('md_50ns',25000000,0)]
LIG='R31'; NLIG=57; WIN_B,WIN_E='20000','50000'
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
        print('  [preflight %s] GPU busy %s; wait 30s'%(tag,g),flush=True); time.sleep(30)

def newest(pat):
    ds=sorted(glob.glob(str(CB/pat))); C.need(len(ds)>=1,'no build dir %s'%pat); return Path(ds[-1])/'prep'

def run_system(work):
    for i,(st,n,fc) in enumerate(STAGES):
        prev=STAGES[i-1][0] if i else 'start'
        if (work/(st+'.gro')).exists(): print('  %s/%s done, skip'%(work.name,st),flush=True); continue
        wait_gpu_free('%s/%s'%(work.name,st))
        C.run_stage(work,st,n,fc,prev); print('  %s/%s complete (%s)'%(work.name,st,datetime.datetime.now().strftime('%H:%M:%S')),flush=True)
    (work/'SYSTEM_COMPLETE').write_text('done\n')

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--after-pid',type=int,required=True); ap.add_argument('--execute',action='store_true')
    a=ap.parse_args()
    holo=newest('Ro_S2_native_*'); apo=newest('apo_S2_native_*')
    print('HOLD TEST: holo=%s  apo=%s'%(holo.name,apo.name),flush=True)
    print('  wait-pid %d alive=%s | GPU now %s'%(a.after_pid,pid_alive(a.after_pid),gpu_gmx()),flush=True)
    for w in (holo,apo): C.need((w/'em.tpr').exists(),'%s missing em.tpr'%w.name)
    if not a.execute: print('DRY-RUN. add --execute to arm.',flush=True); return
    C.OUTROOT.mkdir(exist_ok=True)
    print('waiting for pid %d (ens2 extension)...'%a.after_pid,flush=True)
    while pid_alive(a.after_pid): time.sleep(60)
    print('pid gone (%s); settle 120s'%datetime.datetime.now().strftime('%H:%M:%S'),flush=True); time.sleep(120)
    qenv=None; t0=time.time()
    print('waiting up to 10min for KRAS as sole GPU job...',flush=True)
    while time.time()-t0<600:
        g=gpu_gmx()
        if len(g)==1: print('KRAS up %s; teardown_partner'%g,flush=True); qenv=C.teardown_partner(); break
        if len(g)>=2: print('unexpected %d gmx %s; wait'%(len(g),g),flush=True)
        time.sleep(30)
    if qenv is None: print('KRAS absent; GPU free, proceed',flush=True)
    try:
        for tag,w in (('holo',holo),('apo',apo)):
            print('\n===== run %s %s (%s) ====='%(tag,w.name,datetime.datetime.now().strftime('%H:%M:%S')),flush=True)
            try: run_system(w)
            except Exception as e: print('  *** %s FAILED: %s'%(tag,e),flush=True)
        print('\nMD done; scoring ddG(holo-apo) 20-100ns...',flush=True)
        od=C.OUTROOT/'hold_Ro_S2_native'
        cmd=[MD_PY,SCORER,'--holo-prep',str(holo),'--apo-prep',str(apo),
             '--holo-traj-base','md_50ns','--apo-traj-base','md_50ns','--win-b',WIN_B,'--win-e',WIN_E,
             '--lig',LIG,'--nlig',str(NLIG),'--label','hold_Ro_S2_native','--out',str(od)]
        subprocess.run(cmd,stdout=open(C.OUTROOT/'hold_Ro_S2_native.log','w'),stderr=subprocess.STDOUT)
        v=od/'VERDICT.txt'; print(v.read_text() if v.exists() else 'no verdict — see hold_Ro_S2_native.log',flush=True)
    finally:
        print('\n--- relaunch partner ---',flush=True)
        try:
            if qenv is not None: C.relaunch_partner(qenv)
            else:
                plog=C.OUTROOT/('partner_relaunch_%s.log'%datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
                subprocess.Popen(['bash',PARTNER_SH],cwd=str(PARTNER_DIR),env=dict(os.environ,GMX=C.GMX),stdout=open(plog,'w'),stderr=subprocess.STDOUT,start_new_session=True)
                print('relaunched partner (manual); %s'%plog,flush=True)
        except Exception as e:
            print('*** PARTNER RELAUNCH FAILED: %s\n*** manual: cd %s && bash %s'%(e,PARTNER_DIR,PARTNER_SH),flush=True)
    print('\nDONE (%s). ddG verdict in %s'%(datetime.datetime.now().strftime('%H:%M:%S'),C.OUTROOT),flush=True)

if __name__=='__main__': main()
