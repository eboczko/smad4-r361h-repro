#!/usr/bin/env python3
"""Generalized campaign builder: dock -> place -> solvate/ionize -> em-ready, for any (ligand, site, frame).
Generalizes place_s2_gop.py + build_s2_prep.py. CPU-only / GPU-free. Build ONE system at a time:

    /home/rad/miniforge3/envs/vina/bin/python3 build_campaign.py --system Ro_S2_142
    ... verify printed clashes/signature + 'em.tpr OK', then the next.

Systems: Ro_S2_142, CAP_S2_142, apo_S1_178, GOP_S1_178, Ro_S1_178, CAP_S1_178
(apo@S2 is reused from the running GOP@S2 build; not rebuilt here.)
"""
import argparse, collections, datetime, json, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np
from meeko import PDBQTMolecule, RDKitMolCreate
from rdkit import Chem

P3 = Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300')
GMX = '/usr/local/gromacs2025.4/bin/gmx'
VINA = '/home/rad/miniforge3/envs/smad_screen/bin/vina'
NPROT = 9676
# gmx MD source for the receptor snapshot (100-200 ns segment covers 142 & 178 ns)
SRC_TPR = P3/'04_R361H/production_100_200ns/md_200ns.tpr'
SRC_XTC = P3/'04_R361H/production_100_200ns/md_200ns.part0002.xtc'
BASE_SHARED = P3/'07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/holo/shared'
R31_FIXED = P3/'07_ligand_md/R31_forcefield_fixed_20261021/R31_parameters.itp'
CAP_SHARED = P3/'07_ligand_md/CAPMATINIB_019/matched_310K/cap019_matched_controls/preparation_20261019_085638_942765/holo_CAP019/shared'
GOP_QM = P3/'06_docking/20_literature_benchmarks/qm_geometry_20261005_143050_518158/GOP/opt.xyz'
LIT = P3/'06_docking/20_literature_benchmarks'
RECEP = P3/'06_docking/22_wt_vs_mut_dock/receptors/mut'
CAP_DOCK = P3/'06_docking/21_benchmark_site_library_screen/capmatinib_atogepant_repeat_20261013_001101_197142/CAPMATINIB_screened/input.pdbqt'
APO_MDP = P3/'04_R361H/production/md_100ns.mdp'
BOX_NM = 12.39647

# site pocket residues (author numbering) -> docking box
POCKET = {
 'S2': {'A': {245,246,247,248,249,263,265,268,269,273,274,275}, 'C': {231,234,236,238,243,247,249,397,399,401}},
 'S1': {'A': {242,243}, 'B': {333,334,336,371,528}, 'C': {242,243,245,246}},
 'LESION': {'B': {361}, 'A': {408,409}},   # the R361H lesion: His361(B) <-> Asp408/Lys409(A) salt bridge
}
SIGCHK = {'S2': lambda near: ('C:399' in near) and any(x in near for x in ('C:243','A:268','A:243')),
          'S1': lambda near: any(x in near for x in ('B:334','B:371','A:243','C:243')),
          'LESION': lambda near: ('B:361' in near) and ('A:408' in near)}   # pose must touch BOTH lesion partners

SYSTEMS = {
 'Ro_S2_142':  dict(lig='R31', mol='R31', nlig=57, site='S2', fr=142, dock=LIT/'site_discovery_v1/inputs/RO_31_8220_p001.pdbqt', recon=None),
 'CAP_S2_142': dict(lig='CAP', mol='CAP', nlig=48, site='S2', fr=142, dock=CAP_DOCK, recon=None),
 'GOP_S1_178': dict(lig='GOP', mol='GOP', nlig=60, site='S1', fr=178, dock=LIT/'site_discovery_v1/inputs/GO_6983_p001.pdbqt', recon='GOP'),
 'Ro_S1_178':  dict(lig='R31', mol='R31', nlig=57, site='S1', fr=178, dock=LIT/'site_discovery_v1/inputs/RO_31_8220_p001.pdbqt', recon=None),
 'CAP_S1_178': dict(lig='CAP', mol='CAP', nlig=48, site='S1', fr=178, dock=CAP_DOCK, recon=None),
 'apo_S1_178': dict(lig=None, site='S1', fr=178),
 # --- lesion trio (frame 162 ns): Ro + charged Go, both arm->Asp408 test, + one shared matched apo ---
 'Ro_LESION_162':  dict(lig='R31', mol='R31', nlig=57, site='LESION', fr=162, dock=LIT/'site_discovery_v1/inputs/RO_31_8220_p001.pdbqt', recon=None),
 'Go_LESION_162':  dict(lig='GOP', mol='GOP', nlig=60, site='LESION', fr=162, dock=LIT/'site_discovery_v1/inputs/GO_6983_p001.pdbqt', recon='GOP'),
 'apo_LESION_162': dict(lig=None, site='LESION', fr=162),
}
STAGES = [('em',50000,1000),('nvt',100000,1000),('npt',250000,1000),('npt_weak',250000,100),('md_100ns',50000000,0)]

def die(m): raise SystemExit('FAIL: ' + m)
def kabsch(P, Q):
    pc=P-P.mean(0); qc=Q-Q.mean(0); U,S,Vt=np.linalg.svd(pc.T@qc); d=np.sign(np.linalg.det(Vt.T@U.T))
    R=Vt.T@np.diag([1,1,d])@U.T; return R, Q.mean(0)-R@P.mean(0)
def itp_atoms(p):
    names=[]; el=[]; bonds=[]; sec=''
    for l in Path(p).read_text().splitlines():
        s=l.split(';')[0].strip()
        if s.startswith('['): sec=s.strip('[] ').strip(); continue
        if not s or s.startswith('#'): continue
        w=s.split()
        if sec=='atoms' and len(w)>=5: names.append(w[4]); el.append(w[4].lstrip('0123456789')[0])
        elif sec=='bonds' and len(w)>=2: bonds.append((int(w[0])-1,int(w[1])-1))
    return names, el, bonds
def gmol(el, bo):
    m=Chem.RWMol()
    for e in el: m.AddAtom(Chem.Atom(e))
    for i,j in bo: m.AddBond(i,j,Chem.BondType.SINGLE)
    mm=m.GetMol()
    for a in mm.GetAtoms(): a.SetNoImplicit(True)
    return mm

def make_shared(work, lig):
    sh = work/'shared'; shutil.copytree(BASE_SHARED, sh, dirs_exist_ok=True)
    if lig == 'R31': shutil.copy2(R31_FIXED, sh/'R31_parameters.itp')      # use the QM-fixed dihedral
    if lig == 'CAP':
        shutil.copy2(CAP_SHARED/'CAP.itp', sh/'CAP.itp'); shutil.copy2(CAP_SHARED/'CAP_parameters.itp', sh/'CAP_parameters.itp')
    return sh

def dock(cfg, work):
    fr = RECEP/('%dns'%cfg['fr']); receptor = fr/'receptor.pdbqt'; frame = fr/'frame.pdb'
    pts=[];
    for l in frame.read_text().splitlines():
        if not l.startswith(('ATOM  ','HETATM')): continue
        nm=l[12:16].strip(); ch=l[21]
        try: rid=int(l[22:26])
        except ValueError: continue
        if nm.startswith('H') or nm[0].isdigit(): continue
        if ch in POCKET[cfg['site']] and rid in POCKET[cfg['site']][ch]:
            pts.append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
    pts=np.array(pts); need=len(pts)>0 or die('no pocket atoms for %s on %dns'%(cfg['site'],cfg['fr']))
    c=pts.mean(0); size=np.clip(pts.max(0)-pts.min(0)+9.0,20.0,30.0)
    box=work/'box.txt'; box.write_text('center_x=%.3f\ncenter_y=%.3f\ncenter_z=%.3f\nsize_x=%.1f\nsize_y=%.1f\nsize_z=%.1f\n'%(c[0],c[1],c[2],*size))
    poses=work/'poses.pdbqt'
    subprocess.run([VINA,'--receptor',str(receptor),'--ligand',str(cfg['dock']),'--config',str(box),
        '--scoring','vina','--cpu','8','--seed','202610211','--exhaustiveness','32','--num_modes','20','--out',str(poses)],
        stdout=(work/'vina.log').open('w'), stderr=subprocess.STDOUT, check=True)
    print('docked -> %s (box center %.1f %.1f %.1f)'%(poses,*c), flush=True); return poses, frame

def extract_align(work, frame):
    ndx=work/'prot.ndx'
    subprocess.run([GMX,'make_ndx','-f',str(SRC_TPR),'-o',str(ndx)], input='keep 0\na 1-%d\nname 1 PROT\nq\n'%NPROT,
        text=True, stdout=(work/'make_ndx.log').open('w'), stderr=subprocess.STDOUT, check=True)
    protgro=work/'prot.gro'
    subprocess.run([GMX,'trjconv','-s',str(SRC_TPR),'-f',str(SRC_XTC),'-n',str(ndx),'-dump',str(DUMP_PS),
        '-pbc','mol','-o',str(protgro)], input='PROT\n', text=True, stdout=(work/'trjconv.log').open('w'),
        stderr=subprocess.STDOUT, check=True)
    L=protgro.read_text().splitlines(); n=int(L[1]); rows=L[2:2+n]
    if n!=NPROT: die('protein %d != %d'%(n,NPROT))
    pnm=[r[10:15].strip() for r in rows]; prn=[r[5:10].strip() for r in rows]; prid=[int(r[0:5]) for r in rows]
    pxyz=np.array([[float(r[20:28]),float(r[28:36]),float(r[36:44])] for r in rows])*10.0
    box=np.array(list(map(float,L[2+n].split()))[:3])*10.0
    nchain=[len(itp_atoms(work/'shared'/('chain_%s.itp'%c))[0]) for c in 'ABC']
    if sum(nchain)!=n: die('chain itp sum %d != %d'%(sum(nchain),n))
    bounds=[0,nchain[0],nchain[0]+nchain[1],n]
    fca=collections.defaultdict(list)
    for l in frame.read_text().splitlines():
        if l.startswith(('ATOM  ','HETATM')) and l[12:16].strip()=='CA': fca[l[21]].append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
    fca={k:np.array(v) for k,v in fca.items()}
    for ci,ch in enumerate('ABC'):
        lo,hi=bounds[ci],bounds[ci+1]; gca=[i for i in range(lo,hi) if pnm[i]=='CA']
        if len(gca)!=len(fca[ch]): die('chain %s CA %d vs frame %d'%(ch,len(gca),len(fca[ch])))
        pxyz[lo:hi]+=np.round((fca[ch].mean(0)-pxyz[gca].mean(0))/box)*box
    gcaA=[i for i in range(n) if pnm[i]=='CA']; Q=np.vstack([fca[c] for c in 'ABC'])
    R,t=kabsch(pxyz[gcaA], Q); pxyz=(R@pxyz.T).T+t
    rmsd=(((pxyz[gcaA]-Q)**2).sum(1).mean())**0.5
    print('Ca gmx->frame RMSD = %.3f A'%rmsd, flush=True)
    if rmsd>1.0: die('alignment RMSD %.2f too large'%rmsd)
    return dict(n=n,pnm=pnm,prn=prn,prid=prid,pxyz=pxyz,box=box,bounds=bounds)

def place_lig(cfg, work, prot):
    sh=work/'shared'
    pm=PDBQTMolecule.from_file(str(cfg['dock']), skip_typing=True); lig=RDKitMolCreate.from_pdbqt_mol(pm)[0]
    if cfg['recon']=='GOP':
        if lig.GetNumAtoms()!=59: lig=Chem.AddHs(lig, addCoords=True)
        if lig.GetNumAtoms()!=59: die('GOP dock lig %d != 59'%lig.GetNumAtoms())
        conf=lig.GetConformer(0); lxyz=np.array([list(conf.GetAtomPosition(i)) for i in range(59)])
        lel=[a.GetSymbol() for a in lig.GetAtoms()]
        gnames,gel,gbonds=itp_atoms(sh/'GON.itp')
        match=gmol(lel,[(b.GetBeginAtomIdx(),b.GetEndAtomIdx()) for b in lig.GetBonds()]).GetSubstructMatch(gmol(gel,gbonds))
        if len(match)!=59: die('GON graph match %d/59'%len(match))
        base=lxyz[list(match)]
        pnames,pel,_=itp_atoms(sh/'GOP.itp')
        if pnames[:59]!=gnames: die('GOP[:59] != GON names')
        qm=np.array([[float(w[1]),float(w[2]),float(w[3])] for w in (l.split() for l in GOP_QM.read_text().splitlines()[2:]) if len(w)==4])
        Rq,tq=kabsch(qm[:59],base); ligxyz=np.vstack([base,(Rq@qm[59]+tq)[None,:]]); names=pnames; el=pel
    else:
        names,el,bonds=itp_atoms(sh/(cfg['lig']+'.itp'))
        if lig.GetNumAtoms()!=cfg['nlig']: lig=Chem.AddHs(lig, addCoords=True)
        if lig.GetNumAtoms()!=cfg['nlig']:
            die('%s dock lig %d != itp %d (atom-count mismatch — needs reconstruction like GOP)'%(cfg['lig'],lig.GetNumAtoms(),cfg['nlig']))
        conf=lig.GetConformer(0); lxyz=np.array([list(conf.GetAtomPosition(i)) for i in range(cfg['nlig'])])
        lel=[a.GetSymbol() for a in lig.GetAtoms()]
        match=gmol(lel,[(b.GetBeginAtomIdx(),b.GetEndAtomIdx()) for b in lig.GetBonds()]).GetSubstructMatch(gmol(el,bonds))
        if len(match)!=cfg['nlig']: die('%s graph match %d/%d'%(cfg['lig'],len(match),cfg['nlig']))
        ligxyz=lxyz[list(match)]
    return names, el, ligxyz

def write_complex(work, prot, cfg, names=None, el=None, ligxyz=None):
    n=prot['n']; pnm,prn,prid,pxyz,box=prot['pnm'],prot['prn'],prot['prid'],prot['pxyz'],prot['box']
    def g(resid,rn,nm,xyz,idx): return '%5d%-5s%5s%5d%8.3f%8.3f%8.3f'%(resid%100000,rn,nm,idx%100000,xyz[0]/10,xyz[1]/10,xyz[2]/10)
    holo = cfg.get('lig') is not None
    if holo:
        prot_heavy=np.array([pxyz[i] for i in range(n) if not pnm[i].lstrip('0123456789').startswith('H')])
        pkey=['%s:%d'%(c,prid[i]) for ci,c in enumerate('ABC') for i in range(prot['bounds'][ci],prot['bounds'][ci+1]) if not pnm[i].lstrip('0123456789').startswith('H')]
        gh=ligxyz[[k for k,e in enumerate(el) if e!='H']]
        D=np.sqrt(((gh[:,None,:]-prot_heavy[None,:,:])**2).sum(2))
        near=sorted({pkey[j] for j in np.where((D<=4.5).any(0))[0]}, key=lambda s:(s[0],int(s.split(':')[1])))
        cl=int((D<1.6).sum()); mind=float(D.min()); ok=SIGCHK[cfg['site']](near)
        print('contacts(<=4.5A):',' '.join(near), flush=True)
        print('min %.2f A | clashes<1.6A: %d | %s signature: %s'%(mind,cl,cfg['site'],ok), flush=True)
    d=work; sh=d/'shared'; rid=max(prid)+1; mol=cfg.get('mol')
    out=['%s complex'%mol if holo else 'apo', str(n+(cfg['nlig'] if holo else 0))]; idx=1
    for i in range(n): out.append(g(prid[i],prn[i],pnm[i],pxyz[i],idx)); idx+=1
    if holo:
        for k in range(cfg['nlig']): out.append(g(rid,mol,names[k],ligxyz[k],idx)); idx+=1
    out.append('%.5f %.5f %.5f'%(box[0]/10,box[1]/10,box[2]/10))
    (d/'complex.gro').write_text('\n'.join(out)+'\n')
    top='#include "shared/protein.ff/forcefield.itp"\n'
    if holo: top+='#include "shared/%s_parameters.itp"\n'%mol
    top+=''.join('#include "shared/chain_%s.itp"\n'%c for c in 'ABC')
    if holo: top+='#include "shared/%s.itp"\n'%mol
    top+='[ system ]\n%s\n[ molecules ]\nProtein_chain_A 1\nProtein_chain_B 1\nProtein_chain_C 1\n'%(mol if holo else 'apo')
    if holo: top+='%s 1\n'%mol
    (d/'topol.top').write_text(top)
    return (n+cfg['nlig']) if holo else n

# ---- prep (solvate/ionize/em) : generalized build_s2_prep ----
def config_mdp(apo, stage, nsteps, fc):
    d={}
    for l in apo.splitlines():
        l=l.split(';')[0]
        if '=' in l: k,v=l.split('=',1); d[k.strip()]=v.strip()
    d.update({'tc-grps':'Solute Solvent','ref-t':'310 310','tau-t':'1 1','nsteps':str(nsteps),'ld-seed':'202610211','tinit':'0','init-step':'0'})
    if stage=='em':
        for k in ['tc-grps','ref-t','tau-t','ld-seed','dt']: d.pop(k,None)
        d.update(integrator='steep',constraints='none',tcoupl='no',pcoupl='no',emtol='1000',emstep='0.005',continuation='no')
    else:
        d.update(continuation='no' if stage=='nvt' else 'yes'); d['gen-vel']='yes' if stage=='nvt' else 'no'
        if stage=='nvt': d.update({'gen-temp':'310','gen-seed':'202610212','pcoupl':'no'})
    if fc: d.update(define='-DBENCH_POSRES -DBENCH_FC=%d'%fc); d['refcoord-scaling']='com'
    return '\n'.join('%s = %s'%(k,v) for k,v in d.items())+'\n'

def add_posres(itp):
    text=Path(itp).read_text()
    if 'BENCH_POSRES' in text: return
    rows=[w for w in (l.split(';')[0].strip().split() for l in text.splitlines()) if len(w)>=8 and w[0].isdigit()]
    heavy=[int(w[0]) for w in rows if float(w[7])>2.0]
    Path(itp).write_text(text.rstrip()+'\n\n#ifdef BENCH_POSRES\n[ position_restraints ]\n'+''.join('%d 1 BENCH_FC BENCH_FC BENCH_FC\n'%i for i in heavy)+'#endif\n')

def prep(work, cfg, nsolute):
    prep=work/'prep'; prep.mkdir(exist_ok=True); sh=work/'shared'
    if not (prep/'shared').exists(): shutil.copytree(sh, prep/'shared')
    top=(work/'topol.top').read_text()
    top=top.replace('[ system ]','#include "shared/protein.ff/tip3p.itp"\n#include "shared/protein.ff/ions.itp"\n[ system ]',1)
    (prep/'topol.top').write_text(top)
    apo=APO_MDP.read_text()
    def run(a,log,stdin=None): subprocess.run([GMX]+a,cwd=prep,input=stdin,text=True,stdout=(prep/log).open('w'),stderr=subprocess.STDOUT,check=True)
    shutil.copy2(work/'complex.gro', prep/'complex.gro')
    run(['editconf','-f','complex.gro','-o','boxed.gro','-c','-box',str(BOX_NM),str(BOX_NM),str(BOX_NM)],'editconf.log')
    run(['solvate','-cp','boxed.gro','-cs','spc216.gro','-p','topol.top','-o','solv.gro'],'solvate.log')
    (prep/'ions.mdp').write_text(config_mdp(apo,'em',50000,0).replace('coulombtype = PME','coulombtype = Cut-off'))
    run(['grompp','-f','ions.mdp','-c','solv.gro','-p','topol.top','-o','ions.tpr','-maxwarn','2'],'ions_grompp.log')
    run(['genion','-s','ions.tpr','-o','start.gro','-p','topol.top','-pname','NA','-nname','CL','-conc','0.15','-neutral','-seed','202610211'],'genion.log','SOL\n')
    Lr=(prep/'start.gro').read_text().splitlines(); n=int(Lr[1]); rows=Lr[2:2+n]
    solute=[i for i,r in enumerate(rows,1) if r[5:10].strip() not in ('SOL','NA','CL')]
    solvent=[i for i,r in enumerate(rows,1) if r[5:10].strip() in ('SOL','NA','CL')]
    if len(solute)!=nsolute: die('solute %d != %d'%(len(solute),nsolute))
    def grp(name,v): return '[ %s ]\n'%name+'\n'.join(' '.join(map(str,v[i:i+15])) for i in range(0,len(v),15))+'\n'
    (prep/'groups.ndx').write_text(grp('Solute',solute)+grp('Solvent',solvent))
    for c in 'ABC': add_posres(sh/('chain_%s.itp'%c)); add_posres(prep/'shared'/('chain_%s.itp'%c))
    if cfg.get('lig'): add_posres(prep/'shared'/(cfg['mol']+'.itp'))
    for st,nn,fc in STAGES: (prep/(st+'.mdp')).write_text(config_mdp(apo,st,nn,fc))
    run(['grompp','-f','em.mdp','-c','start.gro','-r','start.gro','-n','groups.ndx','-p','topol.top','-o','em.tpr','-maxwarn','2'],'em_grompp.log')
    cnt=collections.Counter(r[5:10].strip() for r in rows)
    print('%s: total %d | solute %d | SOL %d | NA %d | CL %d | em.tpr OK'%(work.name,n,len(solute),cnt['SOL'],cnt['NA'],cnt['CL']), flush=True)

def main():
    global DUMP_PS
    ap=argparse.ArgumentParser(); ap.add_argument('--system',required=True,choices=list(SYSTEMS)); a=ap.parse_args()
    cfg=SYSTEMS[a.system]; DUMP_PS=cfg['fr']*1000
    ts=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    work=P3/'07_ligand_md/campaign_builds'/(a.system+'_'+ts); work.mkdir(parents=True)
    print('=== build %s -> %s ==='%(a.system,work), flush=True)
    make_shared(work, cfg.get('lig'))
    frame=RECEP/('%dns'%cfg['fr'])/'frame.pdb'
    if cfg.get('lig'):
        poses,frame=dock(cfg, work); cfg['dock']=poses   # dock, then place from the docked poses
    prot=extract_align(work, frame)
    if cfg.get('lig'):
        names,el,ligxyz=place_lig(cfg, work, prot); nsol=write_complex(work,prot,cfg,names,el,ligxyz)
    else:
        nsol=write_complex(work,prot,cfg)
    prep(work, cfg, nsol)
    (work/'build.json').write_text(json.dumps(dict(system=a.system,work=str(work),nsolute=nsol,frame=str(frame)),indent=2))
    print('\nBUILD DONE:',work, flush=True)
    print('>>> verify clashes ~0 and signature True above; em.tpr compiled. Next system or queue.', flush=True)

if __name__=='__main__':
    main()
