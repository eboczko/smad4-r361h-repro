#!/usr/bin/env python3
# Extend NIL/ZAV md_50ns -> 200 ns, serialized behind the partner, then detached re-score @100-200 ns.
import argparse, os, sys, time, subprocess, glob
sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts')
import run_campaign_queue as C
GMX='/usr/local/gromacs2025.4/bin/gmx'
CB='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds'
APO='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep'
SCR='/home/rad/Desktop/eboczko/scripts/score_pair_win_20261027.py'
OUT='/home/rad/Desktop/claude_out'; PY='/home/rad/miniconda3/envs/md_tools/bin/python3'
NLIG={'NIL':61,'ZAV':94,'SOR':48,'BIL':71}; UNTIL=200000
def alive(p):
    try: os.kill(p,0); return True
    except Exception: return False
def run(cmd,cwd,log):
    with open(log,'w') as f: subprocess.run(cmd,cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--key',required=True,choices=list(NLIG))
    ap.add_argument('--after-pid',type=int,default=0); ap.add_argument('--execute',action='store_true')
    a=ap.parse_args(); K=a.key
    NB=sorted(glob.glob(CB+'/%s_S2_142_*'%K),key=os.path.getmtime,reverse=True)[0]+'/prep'
    print('%s prep: %s'%(K,NB),flush=True)
    for f in ('md_50ns.tpr','md_50ns.cpt','md_50ns.xtc'):
        if not os.path.exists(NB+'/'+f): sys.exit('missing '+f)
    if not a.execute:
        print('DRY RUN ok; key=%s after-pid=%d alive=%s nlig=%d until=%d'%(K,a.after_pid,alive(a.after_pid),NLIG[K],UNTIL)); return
    if a.after_pid>0:
        print('waiting for pid %d...'%a.after_pid,flush=True)
        while alive(a.after_pid): time.sleep(60)
    print('waiting for stable partner...',flush=True); qenv=None
    for _ in range(5760):
        g=C.busy(); wrap=C.pgrep('run_replicates_500ns.sh')
        if len(g)==1 and wrap:
            try: qenv=C.teardown_partner(); break
            except BaseException as e: print('teardown retry (%r)'%e,flush=True); time.sleep(30); continue
        if len(g)==0 and not wrap: break
        time.sleep(30)
    try:
        print('%s extend -> %d ps'%(K,UNTIL),flush=True)
        run([GMX,'convert-tpr','-s','md_50ns.tpr','-until',str(UNTIL),'-o','md_ext.tpr'],NB,NB+'/extend200_convert.log')
        os.replace(NB+'/md_ext.tpr',NB+'/md_50ns.tpr')
        run([GMX,'mdrun','-deffnm','md_50ns','-cpi','md_50ns.cpt','-ntmpi','1','-ntomp','16','-pin','on','-gpu_id','0','-nb','gpu','-pme','gpu','-bonded','gpu','-update','gpu','-tunepme','-cpt','15'],NB,NB+'/md_200ns_console.log')
        open(NB+'/%s_EXT200_DONE'%K,'w').write('done\n'); print('%s extended to 200 ns'%K,flush=True)
    finally:
        print('relaunch partner',flush=True)
        if qenv is not None: C.relaunch_partner(qenv)
    out=OUT+'/fda_%s_S2_142_ext200'%K
    cmd=('setsid nohup %s %s --holo-prep %s --apo-prep %s --lig %s --nlig %d '
         '--holo-traj-base md_50ns --apo-traj-base md_100ns --win-b 100000 --win-e 200000 --dt 100 '
         '--label %s_S2_142_ext200 --out %s </dev/null >%s/fda_%s_ext200_score.log 2>&1 & disown'
         %(PY,SCR,NB,APO,K,NLIG[K],K,out,OUT,K))
    subprocess.Popen(['bash','-lc',cmd]); print('launched 100-200 ns re-score',flush=True)
if __name__=='__main__': main()
