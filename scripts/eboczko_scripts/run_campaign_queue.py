#!/usr/bin/env python3
"""Back-to-back campaign queue: pause the partner ONCE, run all six built productions in order,
auto-score each holo (matched MM/GBSA + Arg268 contacts) in the background as the GPU moves on,
relaunch the partner at the end, compile a ranked summary. Extends run_s2_pair.py.

Order: apo_S1_178 (control) -> GOP_S1_178, Ro_S1_178, CAP_S1_178 (vs apo_S1) -> Ro_S2_142, CAP_S2_142 (vs apo_S2).

    python3 run_campaign_queue.py                 # DRY-RUN: resolve builds, partner, scoring plan
    setsid nohup /home/rad/miniconda3/envs/md_tools/bin/python3 -u run_campaign_queue.py --execute \
        > ~/Desktop/claude_out/campaign_$(date +%Y%m%d_%H%M%S).log 2>&1 &
"""
import os, re, sys, time, signal, shutil, subprocess, datetime
from pathlib import Path

GMX='/usr/local/gromacs2025.4/bin/gmx'
R=Path('/home/rad/Desktop/Israel_Replicates'); QSH=R/'run_replicates_500ns.sh'
P3=Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300')
CAMP=P3/'07_ligand_md/campaign_builds'
APO_S2=P3/'07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep'
SCORER=str(Path(__file__).resolve().parent/'score_pair.py'); PY='/home/rad/miniconda3/envs/md_tools/bin/python3'
OUTROOT=Path.home()/'Desktop'/'claude_out'
STAGES=[('em',50000,1000),('nvt',100000,1000),('npt',250000,1000),('npt_weak',250000,100),('md_100ns',50000000,0)]
QUEUE=[('apo_S1_178',None),
       ('GOP_S1_178',dict(lig='GOP',nlig=60,apo='S1')),
       ('Ro_S1_178', dict(lig='R31',nlig=57,apo='S1')),
       ('CAP_S1_178',dict(lig='CAP',nlig=48,apo='S1')),
       ('Ro_S2_142', dict(lig='R31',nlig=57,apo='S2')),
       ('CAP_S2_142',dict(lig='CAP',nlig=48,apo='S2'))]

def need(v,m):
    if not v: raise SystemExit('ABORT: '+m)
def latest(name):
    ds=sorted(CAMP.glob(name+'_*')); return ds[-1] if ds else None
def busy():
    s=subprocess.check_output(['nvidia-smi','--query-compute-apps=pid,process_name','--format=csv,noheader'],text=True)
    return [int(l.split(',')[0]) for l in s.splitlines() if l.strip() and 'rustdesk' not in l.lower()]
def pgrep(p): return [int(x) for x in subprocess.run(['pgrep','-f',p],capture_output=True,text=True).stdout.split()]
def proc(pid):
    q=Path('/proc')/str(pid)
    try: s=(q/'stat').read_text().rsplit(')',1)[1].split()
    except (FileNotFoundError,IndexError): return None
    try: cwd=str((q/'cwd').resolve())
    except Exception: cwd='?'
    return dict(state=s[0],cwd=cwd)
def ckpt(p):
    if not Path(p).exists(): return None
    q=subprocess.run([GMX,'dump','-cp',str(p)],capture_output=True,text=True)
    m=re.search(r'(?m)^\s*step\s*=\s*(\d+)',q.stdout+q.stderr); return int(m.group(1)) if m else None
def move_dumps(bk):
    for fld in R.glob('KRAS_12*'):
        du=sorted(fld.glob('step*.pdb'))
        if du:
            dest=bk/fld.name; dest.mkdir(parents=True,exist_ok=True)
            for f in du: shutil.move(str(f),str(dest/f.name))
            print('  moved %d step*.pdb from %s'%(len(du),fld.name),flush=True)

def teardown_partner():
    queue=sorted(set(pgrep('run_replicates_500ns.sh'))); need(queue,'no partner queue running')
    qenv=dict(x.split('=',1) for x in Path('/proc/%d/environ'%min(queue)).read_bytes().decode(errors='replace').split('\0') if '=' in x)
    md=[p for p in pgrep('gmx mdrun') if (proc(p) or {}).get('cwd','?').startswith(str(R))]; gpu=busy()
    print('queue',queue,'| partner mdrun',md,'| GPU',gpu,flush=True)
    need(md and set(md)==set(gpu),'partner mdrun must be the only GPU job; mdrun=%s gpu=%s'%(md,gpu))
    cpt=Path((proc(md[0]) or {})['cwd'])/'md_0_1.cpt'; s0=ckpt(cpt); print('partner ckpt',s0,flush=True)
    for p in queue:
        try: os.kill(p,signal.SIGSTOP)
        except ProcessLookupError: pass
    for p in md:
        try: os.kill(p,signal.SIGTERM)
        except ProcessLookupError: pass
    for _ in range(1200):
        if not busy(): break
        time.sleep(0.5)
    need(not busy(),'GPU still busy after SIGTERM (partner frozen — SIGCONT it)')
    s1=ckpt(cpt); need(s1 is not None and s0 is not None and s1>=s0,'partner ckpt did not advance %s->%s'%(s0,s1))
    print('partner checkpointed %s->%s; GPU free'%(s0,s1),flush=True)
    move_dumps(Path.home()/'Desktop'/('kras_dumps_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S')))
    for p in queue+pgrep('gmx mdrun'):
        try: os.kill(p,signal.SIGKILL)
        except ProcessLookupError: pass
    time.sleep(2); need(not busy(),'GPU busy after teardown'); return qenv

def relaunch_partner(qenv):
    log=R/('queue_relaunch_%s.log'%datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
    env=dict(os.environ,**qenv); env['GMX']=GMX
    qp=subprocess.Popen(['bash',str(QSH)],cwd=str(R),env=env,stdout=open(log,'w'),stderr=subprocess.STDOUT,start_new_session=True)
    print('relaunched partner pid %d; log %s'%(qp.pid,log),flush=True); time.sleep(45)
    print('GPU after relaunch:',busy(),flush=True)

def mdflags(st):
    base=['-ntmpi','1','-ntomp','16','-pin','on','-gpu_id','0','-nb','gpu']
    if st=='em': return base+['-pme','cpu']
    if st=='md_100ns': return base+['-pme','gpu','-bonded','gpu','-update','gpu','-tunepme','-cpt','15']
    return base+['-pme','gpu','-cpt','15']

def run_stage(prep,st,n,fc,prev):
    env=dict(os.environ,OMP_NUM_THREADS='16')
    def gx(args,log,stdin=None):
        with (prep/log).open('a') as f:
            subprocess.run([GMX]+list(map(str,args)),cwd=prep,env=env,input=stdin,text=True,stdout=f,stderr=subprocess.STDOUT,check=True)
    if not (prep/(st+'.tpr')).exists():
        args=['grompp','-f',st+'.mdp','-c',prev+'.gro','-p','topol.top','-n','groups.ndx','-o',st+'.tpr','-pp',st+'_proc.top','-maxwarn','2']
        if st not in ('em','nvt'): args+=['-t',prev+'.cpt']
        if fc: args+=['-r','start.gro']
        gx(args,st+'_grompp.log')
    if st=='md_100ns': need(not re.search(r'\[\s*position_restraints\s*\]',(prep/(st+'_proc.top')).read_text()),'production has restraints!')
    need(not (prep/(st+'.log')).exists(),'partial %s in %s'%(st,prep))
    gx(['mdrun','-deffnm',st]+mdflags(st),st+'_console.log')
    log=(prep/(st+'.log')).read_text(); need(not re.search('LINCS WARNING|Constraint error|Fatal error',log,re.I),'%s error'%st)
    if st=='em': need(float(re.findall(r'Maximum force\s*=\s*([\d.eE+\-]+)',log)[-1])<1000,'EM not converged')

def main():
    execute='--execute' in sys.argv; OUTROOT.mkdir(exist_ok=True)
    preps={}
    for name,_ in QUEUE:
        d=latest(name); need(d,'no build for %s'%name); preps[name]=d/'prep'; need((preps[name]/'em.tpr').exists(),'%s em.tpr missing'%name)
    apo={'S1':preps['apo_S1_178'],'S2':APO_S2}
    print('=== campaign queue ===',flush=True)
    for name,sc in QUEUE:
        role='apo-control' if sc is None else 'holo %s vs apo@%s'%(sc['lig'],sc['apo'])
        print('  %-12s %s  [%s]'%(name,role,preps[name]),flush=True)
    print('apo@S2 =',apo['S2'],'(exists: %s)'%(apo['S2']/'md_100ns.gro').exists(),flush=True)
    if not execute:
        q=sorted(set(pgrep('run_replicates_500ns.sh'))); print('\nDRY-RUN. partner queue:',q or 'NOT RUNNING','\nre-run with --execute (detached).',flush=True); return

    qenv=teardown_partner(); scorers=[]
    try:
        for name,sc in QUEUE:
            prep=preps[name]; print('\n===== %s ====='%name,flush=True)
            for i,(st,n,fc) in enumerate(STAGES):
                prev=STAGES[i-1][0] if i else 'start'
                if (prep/(st+'.log')).exists() and (prep/(st+'.gro')).exists(): print('  %s/%s done, skip'%(name,st),flush=True); continue
                run_stage(prep,st,n,fc,prev); print('  %s/%s complete'%(name,st),flush=True)
            (prep/'SYSTEM_COMPLETE').write_text('done\n')
            if sc is not None:
                ap=apo[sc['apo']]
                if not (ap/'md_100ns.gro').exists():
                    print('  !! apo@%s not finished (%s) — scoring %s deferred'%(sc['apo'],ap,name),flush=True); continue
                od=OUTROOT/('score_%s_%s'%(name,datetime.datetime.now().strftime('%H%M%S')))
                cmd=[PY,SCORER,'--holo-prep',str(prep),'--apo-prep',str(ap),'--lig',sc['lig'],'--nlig',str(sc['nlig']),'--label',name,'--out',str(od)]
                lg=open(OUTROOT/('score_%s.log'%name),'w')
                p=subprocess.Popen(cmd,stdout=lg,stderr=subprocess.STDOUT,start_new_session=True)
                scorers.append((name,p,od)); print('  scoring launched (bg) -> %s'%od,flush=True)
        print('\nALL PRODUCTIONS COMPLETE.',flush=True)
    finally:
        print('\n--- relaunch partner (finally) ---',flush=True); relaunch_partner(qenv)
    print('\nwaiting for %d scorers...'%len(scorers),flush=True)
    rows=[]
    for name,p,od in scorers:
        p.wait()
        v=(od/'VERDICT.txt'); c=(od/'contacts'/'contact_summary.txt')
        dd=re.search(r'ddG = holo - apo = ([-+\d.]+)',v.read_text()) if v.exists() else None
        arg=re.search(r'Asp537B-Arg268C.*?\|\s*([\d.]+) A,\s*(\d+)%.*?\|\s*([\d.]+) A,\s*(\d+)%',c.read_text()) if c.exists() else None
        rows.append((name, dd.group(1) if dd else '?', '%s%%/%s%%'%(arg.group(2),arg.group(4)) if arg else '?'))
        print('  %s done'%name,flush=True)
    summ=['=== CAMPAIGN SUMMARY ===','%-12s  ddG(holo-apo)  Arg268(holo/apo %%<4A)'%'system']+['%-12s  %-13s  %s'%r for r in sorted(rows,key=lambda x:float(x[1]) if x[1] not in('?',) else 9e9)]
    (OUTROOT/'campaign_summary.txt').write_text('\n'.join(summ)); print('\n'.join(summ),flush=True)

if __name__=='__main__': main()
