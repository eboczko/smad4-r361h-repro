#!/usr/bin/env python3
"""Native-seed hold-test builds via POSE TRANSPLANT (no docking/meeko): place the validated Ro@S2
pose from Ro_S2_142 onto the NATIVE-interface mutant (production@0) by superposing SMAD3 (chains A+C),
then reuse build_campaign's write_complex/prep. Builds holo (Ro@S2) + matched apo.
Run: /home/rad/miniforge3/envs/vina/bin/python3 transplant_build_20261102.py  (CPU only)"""
import importlib.util, datetime, json
import numpy as np
from pathlib import Path
SC='/home/rad/Desktop/eboczko/scripts/build_campaign_20261024.py'
spec=importlib.util.spec_from_file_location('bc', SC); BC=importlib.util.module_from_spec(spec); spec.loader.exec_module(BC)
P3=BC.P3
BC.SRC_TPR=P3/'04_R361H/production/md_100ns.tpr'
BC.SRC_XTC=P3/'04_R361H/production/md_100ns.xtc'
BC.DUMP_PS=0
NATIVE_FRAME=P3/'06_docking/22_wt_vs_mut_dock/receptors/mut/0ns/frame.pdb'
RO_SRC=P3/'07_ligand_md/campaign_builds/Ro_S2_142_20261021_174412/prep/complex.gro'

def read_gro(p):
    L=Path(p).read_text().splitlines(); n=int(L[1]); rows=L[2:2+n]
    nm=[r[10:15].strip() for r in rows]; rn=[r[5:10].strip() for r in rows]
    xyz=np.array([[float(r[20:28]),float(r[28:36]),float(r[36:44])] for r in rows])*10.0
    return nm,rn,xyz

def transplant(work, prot, names):
    nchain=[len(BC.itp_atoms(work/'shared'/('chain_%s.itp'%c))[0]) for c in 'ABC']
    nA,nB,nC=nchain; NP=nA+nB+nC
    nm,rn,xyz=read_gro(RO_SRC)
    ro=[i for i,r in enumerate(rn) if r=='R31']
    if len(ro)!=len(names): raise SystemExit('R31 in gro %d != itp %d'%(len(ro),len(names)))
    ro_xyz=xyz[ro]
    srcCA=[i for i in range(0,nA) if nm[i]=='CA']+[i for i in range(nA+nB,NP) if nm[i]=='CA']
    src_ca=xyz[srcCA]
    b=prot['bounds']; pnm=prot['pnm']; px=prot['pxyz']
    natCA=[i for i in range(b[0],b[1]) if pnm[i]=='CA']+[i for i in range(b[2],b[3]) if pnm[i]=='CA']
    nat_ca=px[natCA]
    if len(src_ca)!=len(nat_ca): raise SystemExit('SMAD3 CA src %d nat %d'%(len(src_ca),len(nat_ca)))
    R,t=BC.kabsch(src_ca, nat_ca)
    lig=(R@ro_xyz.T).T+t
    rmsd=float((((R@src_ca.T).T+t-nat_ca)**2).sum(1).mean()**0.5)
    return lig, rmsd

def build(name, cfg, holo):
    ts=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    work=P3/'07_ligand_md/campaign_builds'/('%s_%s'%(name,ts)); work.mkdir(parents=True)
    print('\n=== build %s -> %s ==='%(name,work),flush=True)
    BC.make_shared(work, cfg.get('lig'))
    prot=BC.extract_align(work, NATIVE_FRAME)
    if holo:
        names,el,bonds=BC.itp_atoms(work/'shared'/'R31.itp')
        lig,rmsd=transplant(work, prot, names)
        print(' SMAD3 superpose RMSD = %.3f A ; Ro transplanted (%d atoms)'%(rmsd,len(lig)),flush=True)
        nsol=BC.write_complex(work, prot, cfg, names, el, lig)
    else:
        nsol=BC.write_complex(work, prot, cfg)
    BC.prep(work, cfg, nsol)
    (work/'build.json').write_text(json.dumps(dict(system=name,work=str(work),nsolute=nsol),indent=2))
    print('BUILD DONE: %s (nsolute=%d)'%(work,nsol),flush=True); return work

holo=build('Ro_S2_native', dict(lig='R31',mol='R31',nlig=57,site='S2',fr=0,recon=None), True)
apo =build('apo_S2_native', dict(lig=None,site='S2',fr=0), False)
print('\nBOTH DONE\n holo %s\n apo  %s'%(holo,apo),flush=True)
