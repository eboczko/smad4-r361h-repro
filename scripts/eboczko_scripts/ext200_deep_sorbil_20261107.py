#!/usr/bin/env python3
import os,sys,time,glob,subprocess,re
CB='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds'
APO='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep'
SCR='/home/rad/Desktop/eboczko/scripts/score_pair_win_20261027.py'
ALLO='/home/rad/Desktop/eboczko/scripts/allostery_rmsf_20261106.py'
PY='/home/rad/miniconda3/envs/md_tools/bin/python3'
O='/home/rad/Desktop/claude_out'; BASE=O+'/ext200_deep'
KEYS={'SOR':48,'BIL':71}
def nb(k): return sorted(glob.glob(CB+'/%s_S2_142_*'%k),key=os.path.getmtime)[-1]+'/prep'
def waitfor(p,label,every=120):
    print('[%s] waiting: %s'%(label,p),flush=True)
    while not os.path.exists(p): time.sleep(every)
    print('[%s] present: %s'%(label,p),flush=True)
def num(path,pat):
    try:
        for L in open(path):
            m=re.search(pat,L)
            if m: return m.group(1)
    except Exception: pass
    return None
def main():
    os.makedirs(BASE,exist_ok=True)
    for K in ('SOR','BIL'):
        NB=nb(K); N=KEYS[K]
        waitfor(NB+'/%s_EXT200_DONE'%K, K)
        E=BASE+'/%s/energy'%K; os.makedirs(E,exist_ok=True)
        open(BASE+'/%s_curve.txt'%K,'w').write('# %s matched MM/GBSA by 10 ns, 100-200 ns\n'%K)
        for b in range(50000,200000,10000):
            e=b+10000; lab='%s_%d_%d'%(K,b//1000,e//1000); od=E+'/'+lab
            with open(E+'/%s.log'%lab,'w') as f:
                subprocess.run([PY,SCR,'--holo-prep',NB,'--apo-prep',APO,'--lig',K,'--nlig',str(N),
                    '--holo-traj-base','md_50ns','--apo-traj-base','md_100ns',
                    '--win-b',str(b),'--win-e',str(e),'--dt','100','--label',lab,'--out',od],
                    stdout=f,stderr=subprocess.STDOUT)
            v=od+'/VERDICT.txt'
            h=num(v,r'holo.*=\s*(-?[0-9.]+)'); a=num(v,r'^apo\s*=\s*(-?[0-9.]+)'); d=num(v,r'ddG.*=\s*(-?[0-9.]+)')
            line='%-14s holo=%s apo=%s ddG=%s'%(lab,h,a,d)
            open(BASE+'/%s_curve.txt'%K,'a').write(line+'\n'); print('[%s] '%K+line,flush=True)
        # allostery over the 100-200 ns window (baked ext200 re-score produces the whole.xtc)
        waitfor(O+'/fda_%s_S2_142_ext200/holo/solute/whole.xtc'%K, K+' resc-holo')
        waitfor(O+'/fda_%s_S2_142_ext200/apo/solute/whole.xtc'%K,  K+' resc-apo')
        env=dict(os.environ); env['FDA_SUFFIX']='_ext200'; env['ALIGN']='B'
        with open(BASE+'/%s_allostery.log'%K,'w') as f:
            subprocess.run([PY,ALLO,K],stdout=f,stderr=subprocess.STDOUT,env=env)
        print('[%s] allostery(ext200) done'%K,flush=True)
    print('EXT200 DEEP DONE ->',BASE,flush=True)
if __name__=='__main__': main()
