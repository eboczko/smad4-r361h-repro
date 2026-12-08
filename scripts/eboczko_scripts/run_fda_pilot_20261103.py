#!/usr/bin/env python3
# run_fda_pilot_20261103.py [--after-pid N] [--execute]
# NIL + ZAV holos: em->nvt->npt->npt_weak->md_50ns on GPU, serialized behind the KRAS partner.
# MD only; ddG scoring is launched separately (detached) once MD completes.
import argparse, os, sys, time, shutil, glob, re
from pathlib import Path
sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts')
import run_campaign_queue as C
CB=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds')
FALLBACK_TPL=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/lesion_apo_20261027/apo_153ns/prep')
OUT=Path('/home/rad/Desktop/claude_out'); OUT.mkdir(parents=True,exist_ok=True)
STAGES=[('em',50000,1000),('nvt',100000,1000),('npt',250000,1000),('npt_weak',250000,100),('md_50ns',25000000,0)]
_orig=C.mdflags
def mdflags2(st):
    if st=='md_50ns': return ['-ntmpi','1','-ntomp','16','-pin','on','-gpu_id','0','-nb','gpu','-pme','gpu','-bonded','gpu','-update','gpu','-tunepme','-cpt','15']
    return _orig(st)
C.mdflags=mdflags2
def newest(key):
    ds=sorted(CB.glob(key+'_*'), key=lambda p:p.stat().st_mtime, reverse=True)
    return ds[0] if ds else None
def src_prep(after_pid):
    try:
        p=Path('/proc/%d/cwd'%after_pid)
        if p.exists(): return Path(os.readlink(p))
    except Exception: pass
    return FALLBACK_TPL
def ensure_mdps(prep, src):
    for m in ('nvt.mdp','npt.mdp','npt_weak.mdp','md_50ns.mdp'):
        if not (prep/m).exists():
            if (src/m).exists(): shutil.copy(src/m, prep/m)
            elif m=='md_50ns.mdp':
                c=next(iter(glob.glob('/home/rad/Desktop/eboczko/**/md_100ns.mdp',recursive=True)),None)
                if not c: sys.exit('no md_50ns/md_100ns template for %s'%prep)
                open(prep/m,'w').write(re.sub(r'(?m)^nsteps.*$','nsteps = 25000000',open(c).read()))
            else: sys.exit('template %s not found for %s'%(m,prep))
    for req in ('em.mdp','groups.ndx','start.gro','em.tpr'):
        if not (prep/req).exists(): sys.exit('%s missing in %s'%(req,prep))
def pid_alive(pid):
    try: os.kill(pid,0); return True
    except Exception: return False
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--after-pid',type=int,default=2924921)
    ap.add_argument('--keys',default='NIL_S2_142,ZAV_S2_142')
    ap.add_argument('--execute',action='store_true')
    a=ap.parse_args()
    systems=[]
    for key in a.keys.split(','):
        d=newest(key)
        if not d: sys.exit('no build for %s'%key)
        systems.append((key,d/'prep'))
    src=src_prep(a.after_pid)
    print('mdp source:',src,flush=True)
    for key,prep in systems: ensure_mdps(prep,src); print('staged mdps:',key,flush=True)
    print('systems:',[str(p) for _,p in systems],flush=True)
    if not a.execute:
        print('DRY RUN ok. after-pid=%d alive=%s. Re-run with --execute (backgrounded).'%(a.after_pid,pid_alive(a.after_pid)),flush=True); return
    if a.after_pid>0:
        print('waiting for pid %d...'%a.after_pid,flush=True)
        while pid_alive(a.after_pid): time.sleep(60)
    print('waiting for a STABLE partner (wrapper + sole GPU mdrun) before teardown',flush=True)
    qenv=None
    for _ in range(2880):
        g=C.busy(); wrap=C.pgrep('run_replicates_500ns.sh')
        if len(g)==1 and wrap:
            print('partner sole GPU %s, wrapper %s; teardown'%(g,wrap),flush=True)
            try: qenv=C.teardown_partner(); break
            except BaseException as e: print('teardown aborted (%r); retry 30s'%e,flush=True); time.sleep(30); continue
        if len(g)==0 and not wrap: print('GPU idle, no partner; proceeding',flush=True); break
        time.sleep(30)
    try:
        for key,prep in systems:
            print('\n===== %s ladder ====='%key,flush=True)
            for i,(st,n,fc) in enumerate(STAGES):
                prev=STAGES[i-1][0] if i else 'start'
                print('  %s n=%d'%(st,n),flush=True)
                C.run_stage(prep,st,n,fc,prev)
            (prep/'PILOT_MD_DONE').write_text(key+' md_50ns complete\n')
            print('  %s DONE (md_50ns.xtc ready); ddG pending'%key,flush=True)
    finally:
        print('\n--- relaunch partner ---',flush=True)
        if qenv is not None: C.relaunch_partner(qenv)
    print('PILOT MD COMPLETE',flush=True)
if __name__=='__main__': main()
