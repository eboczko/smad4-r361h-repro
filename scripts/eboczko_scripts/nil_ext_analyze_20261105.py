import os,sys,glob,time,subprocess,warnings,collections,numpy as np
sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts'); warnings.filterwarnings('ignore')
GMX='/usr/local/gromacs2025.4/bin/gmx'; PY='/home/rad/miniconda3/envs/md_tools/bin/python3'
SCR='/home/rad/Desktop/eboczko/scripts/score_pair_win_20261027.py'
BASE='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md'
CB=BASE+'/campaign_builds'; O='/home/rad/Desktop/claude_out'
APO=BASE+'/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep'
NB=sorted(glob.glob(CB+'/NIL_S2_142_*'),key=os.path.getmtime)[-1]+'/prep'
OUT=O+'/nil_ext_analysis'; os.makedirs(OUT,exist_ok=True)
REF=O+'/fda_NIL_S2_142/holo/full_protein_B_vs_AC/reference.pdb'
AREF=O+'/fda_NIL_S2_142/apo/full_protein_B_vs_AC/reference.pdb'
def log(m): open(OUT+'/run.log','a').write(str(m)+'\n'); print(m,flush=True)
done=NB+'/NIL_EXT100_DONE'; log('waiting for '+done)
for _ in range(4032):
    if os.path.exists(done): break
    time.sleep(300)
time.sleep(120); log('NIL extension done; analyzing 0-100 ns')
# ENERGY by 10 ns: scorer over 10 ns windows 20->100
for wb in range(20000,100000,10000):
    we=wb+10000; lab='NIL_%d_%d'%(wb//1000,we//1000); outd=OUT+'/energy/'+lab
    if os.path.exists(outd+'/VERDICT.txt'): continue
    os.makedirs(outd,exist_ok=True)
    subprocess.run([PY,SCR,'--holo-prep',NB,'--apo-prep',APO,'--lig','NIL','--nlig','61',
        '--holo-traj-base','md_50ns','--apo-traj-base','md_100ns','--win-b',str(wb),'--win-e',str(we),
        '--dt','100','--label',lab,'--out',outd],stdout=open(outd+'/score.log','w'),stderr=subprocess.STDOUT)
    log('scored '+lab)
log('=== ENERGY ddG by 10 ns ===')
for wb in range(20000,100000,10000):
    v=OUT+'/energy/NIL_%d_%d/VERDICT.txt'%(wb//1000,(wb+10000)//1000)
    try: log('%2d-%-3d ns: %s'%(wb//1000,(wb+10000)//1000,[l.strip() for l in open(v) if 'ddG' in l][0]))
    except Exception: log('%2d-%-3d ns: (no verdict)'%(wb//1000,(wb+10000)//1000))
# CONTACTS by 10 ns over 0-100
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array, capped_distance
import contact_network as CN
def protfull(prep,tpr,xtc,ref):
    N=sum(1 for l in open(ref) if l[:6] in ('ATOM  ','HETATM')); out=prep+'/protfull_ext.xtc'
    if os.path.exists(out): os.remove(out)
    subprocess.run('printf "a 1-%d\\nq\\n" | %s make_ndx -f %s -o %s/pf.ndx'%(N,GMX,tpr,prep),shell=True,stdout=subprocess.DEVNULL,stderr=subprocess.STDOUT)
    subprocess.run('printf "a_1-%d\\n" | %s trjconv -s %s -f %s -n %s/pf.ndx -pbc whole -o %s'%(N,GMX,tpr,xtc,prep,out),shell=True,stdout=subprocess.DEVNULL,stderr=subprocess.STDOUT)
    return out
def binc(label,ref,xtc):
    if not os.path.exists(xtc): log(label+': protfull missing'); return
    u=mda.Universe(ref,xtc); sel=CN.chain_sel(u)
    pairs=[(it[0],CN.sidechain(u,sel[it[1]],it[2]),CN.sidechain(u,sel[it[3]],it[4])) for it in CN.CONTACTS]
    Bh=u.select_atoms('(%s) and prop mass>2.0'%sel['B']); ACh=u.select_atoms('((%s) or (%s)) and prop mass>2.0'%(sel['A'],sel['C']))
    t0=None; D=collections.defaultdict(lambda:collections.defaultdict(list))
    for ts in u.trajectory[::10]:
        if t0 is None: t0=ts.time
        b=int((ts.time-t0)//10000)
        for nm,ga,gb in pairs:
            if len(ga) and len(gb): D[b][nm].append(distance_array(ga.positions,gb.positions,box=ts.dimensions).min())
        D[b]['IF'].append(len(capped_distance(Bh.positions,ACh.positions,4.5,box=ts.dimensions)[0]))
    names=[p[0] for p in pairs]
    log('\n=== %s contacts by 10 ns (%%<4A) ==='%label)
    log('bin(ns) | '+' | '.join(n[:12] for n in names)+' | iface')
    for b in sorted(D):
        c=[('%3.0f'%(100*np.mean(np.array(D[b][nm])<4.0))) if D[b][nm] else '-' for nm in names]
        log('%2d-%-3d | '%(b*10,b*10+10)+' | '.join(c)+' | %.0f'%np.mean(D[b]['IF']))
try:
    binc('NIL 0-100', REF, protfull(NB,NB+'/md_50ns.tpr',NB+'/md_50ns.xtc',REF))
    binc('APO 0-100', AREF, protfull(APO,APO+'/md_100ns.tpr',APO+'/md_100ns.xtc',AREF))
except Exception as e: log('contacts error: %r'%e)
log('\nDONE -> '+OUT)
