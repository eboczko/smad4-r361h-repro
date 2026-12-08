#!/usr/bin/env python3
"""Build FDA S2 holos via build_campaign helpers. CPU-only -> em.tpr. One at a time."""
import shutil, datetime, json, subprocess, sys
from pathlib import Path
import importlib.util, numpy as np
spec=importlib.util.spec_from_file_location('BC','/home/rad/Desktop/eboczko/scripts/build_campaign.py')
BC=importlib.util.module_from_spec(spec); spec.loader.exec_module(BC)
P3=BC.P3
FDA=P3/'07_ligand_md/fda_cgenff_20261103'
LIGLIB=P3/'06_docking/21_benchmark_site_library_screen/approved_five_sites_v1/ligands'
TEPO=P3/'07_ligand_md/_preparation/prepare_five_complexes/inputs/TEPOTINIB'
SYS={
 'NIL_S2_142':dict(resn='NIL',oldmol='CHEMBL25',nlig=61,site='S2',fr=142,recon=None,
   dock=LIGLIB/'CHEMBL255863_p001_s001.pdbqt',itp=FDA/'nilotinib/chembl25.itp',prm=FDA/'nilotinib/chembl25.prm'),
 'TEP_S2_142':dict(resn='TEP',oldmol='TEPOTINIB_s001',nlig=66,site='S2',fr=142,recon=None,
   dock=LIGLIB/'CHEMBL3402762_p001_s001.pdbqt',itp=TEPO/'ligand.itp',prm=TEPO/'ligand_parameters.itp'),
 'ZAV_S2_142':dict(resn='ZAV',oldmol='CHEMBL23',nlig=94,site='S2',fr=142,recon=None,
   dock=FDA/'zavegepant_plus1.pdbqt',itp=FDA/'zavegepant_plus1/chembl23.itp',prm=FDA/'zavegepant_plus1/chembl23.prm'),
 'ENT_S2_142':dict(resn='ENT',oldmol='ENT',nlig=75,site='S2',fr=142,recon=None,
   dock=FDA/'entrectinib/entrectinib.pdbqt',itp=FDA/'entrectinib/ENT.itp',prm=FDA/'entrectinib/ENT_parameters.itp'),
 'LAR_S2_142':dict(resn='LAR',oldmol='LAR',nlig=53,site='S2',fr=142,recon=None,
   dock=FDA/'larotrectinib/larotrectinib.pdbqt',itp=FDA/'larotrectinib/LAR.itp',prm=FDA/'larotrectinib/LAR_parameters.itp'),
 'REV_S2_142':dict(resn='REV',oldmol='REV',nlig=87,site='S2',fr=142,recon=None,
   dock=FDA/'revefenacin/revefenacin.pdbqt',itp=FDA/'revefenacin/REV.itp',prm=FDA/'revefenacin/REV_parameters.itp'),
 'AVA_S2_142':dict(resn='AVA',oldmol='AVA',nlig=64,site='S2',fr=142,recon=None,
   dock=FDA/'avapritinib/avapritinib.pdbqt',itp=FDA/'avapritinib/AVA.itp',prm=FDA/'avapritinib/AVA_parameters.itp'),
}
def stage_itp(src,dst,newname,oldname):
    out=[]; inmol=False
    for l in Path(src).read_text().splitlines():
        if l.split(';')[0].strip().replace(' ','').lower()=='[moleculetype]':
            inmol=True; out.append(l); continue
        if inmol and l.split(';')[0].strip():
            out.append(l.replace(oldname,newname,1)); inmol=False; continue
        out.append(l)
    Path(dst).write_text('\n'.join(out)+'\n')
def dock_light(cfg,work,cpu=4):
    fr=BC.RECEP/('%dns'%cfg['fr']); receptor=fr/'receptor.pdbqt'; frame=fr/'frame.pdb'; pts=[]
    for l in frame.read_text().splitlines():
        if not l.startswith(('ATOM  ','HETATM')): continue
        nm=l[12:16].strip(); ch=l[21]
        try: rid=int(l[22:26])
        except ValueError: continue
        if nm.startswith('H') or nm[0].isdigit(): continue
        if ch in BC.POCKET[cfg['site']] and rid in BC.POCKET[cfg['site']][ch]:
            pts.append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
    pts=np.array(pts)
    if len(pts)==0: BC.die('no pocket atoms')
    c=pts.mean(0); size=np.clip(pts.max(0)-pts.min(0)+9.0,20.0,30.0)
    (work/'box.txt').write_text('center_x=%.3f\ncenter_y=%.3f\ncenter_z=%.3f\nsize_x=%.1f\nsize_y=%.1f\nsize_z=%.1f\n'%(c[0],c[1],c[2],*size))
    poses=work/'poses.pdbqt'
    subprocess.run([BC.VINA,'--receptor',str(receptor),'--ligand',str(cfg['dock']),'--config',str(work/'box.txt'),
        '--scoring','vina','--cpu',str(cpu),'--seed','202610211','--exhaustiveness','32','--num_modes','20','--out',str(poses)],
        stdout=(work/'vina.log').open('w'),stderr=subprocess.STDOUT,check=True)
    print('docked -> %s (center %.1f %.1f %.1f)'%(poses,*c),flush=True); return poses,frame
def make_shared_fda(work,cfg):
    sh=work/'shared'; shutil.copytree(BC.BASE_SHARED,sh,dirs_exist_ok=True)
    stage_itp(cfg['itp'],sh/(cfg['resn']+'.itp'),cfg['resn'],cfg['oldmol'])
    shutil.copy2(cfg['prm'],sh/(cfg['resn']+'_parameters.itp')); return sh
def build(name):
    cfg=SYS[name]; cfg['lig']=cfg['resn']; cfg['mol']=cfg['resn']; BC.DUMP_PS=cfg['fr']*1000
    ts=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    work=P3/'07_ligand_md/campaign_builds'/(name+'_'+ts); work.mkdir(parents=True)
    print('=== build %s -> %s ==='%(name,work),flush=True)
    make_shared_fda(work,cfg)
    poses,frame=dock_light(cfg,work); cfg['dock']=poses
    prot=BC.extract_align(work,frame)
    names,el,ligxyz=BC.place_lig(cfg,work,prot)
    nsol=BC.write_complex(work,prot,cfg,names,el,ligxyz)
    BC.prep(work,cfg,nsol)
    (work/'build.json').write_text(json.dumps(dict(system=name,work=str(work),nsolute=nsol),indent=2))
    print('BUILD DONE:',work,flush=True)
if __name__=='__main__': build(sys.argv[1])
