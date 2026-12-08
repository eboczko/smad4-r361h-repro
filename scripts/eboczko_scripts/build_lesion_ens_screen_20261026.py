#!/usr/bin/env python3
"""COMPREHENSIVE lesion pose screen — select from the full 100-frame ensemble dock (not just 3 frames).
Ranks all Ro lesion poses by RAW Vina score (no arm/mimic filter), dedupes by lesion-contact geometry,
and builds the top N DISTINCT poses as 20 ns holos. This covers strong His361-pocket binders AND
cross-lesion bridgers — the full answer to "did we scan all lesion poses".

Pose source = the existing ensemble: 23_lesion_ensemble_dock_*/frames/f_<ps>/{frame_chained.pdb, Ro/poses.pdbqt}
and lesion_dock_poses.csv. Builds reuse the proven build_campaign machinery (extract_align aligns the gmx
protein at that frame to frame_chained.pdb; place_lig graph-matches R31 to the docked pose). GPU-free; em.tpr each.

  # STEP 1 — select distinct top poses from the ensemble (reads CSV + materializes contacts; NO build):
  /home/rad/miniforge3/envs/vina/bin/python3 build_lesion_ens_screen_20261026.py --select
  # STEP 2 — build them (GPU-free):
  /home/rad/miniforge3/envs/vina/bin/python3 build_lesion_ens_screen_20261026.py --build
"""
import argparse, json, sys
from pathlib import Path
import numpy as np

SCRIPTS = Path('/home/rad/Desktop/eboczko/scripts')
sys.path.insert(0, str(SCRIPTS))
import build_campaign_20261024 as B

NTOP = 80                   # consider this many top-score poses before dedupe
NPICK = 6                   # number of distinct systems to build
DEDUP_JACCARD = 0.7
# lesion-region windows for the contact/dedup signature (match the bridge-persistence metric)
B_LES = set(range(345,435)); A_LES = set(range(400,420))
# per-ligand: ensemble-CSV key, MD resname, atom count, reconstruction (GOP needs the H60 QM rebuild)
LIGS = {'Ro': dict(key='Ro', resname='R31', nlig=57, recon=None),
        'Go': dict(key='Go', resname='GOP', nlig=60, recon='GOP')}
LIGKEY=LIG_RESNAME=LIG_NLIG=LIG_RECON=SCREEN=MANIFEST=None   # set in main() from --ligand

def ens_dir():
    ds = sorted((B.P3/'06_docking').glob('23_lesion_ensemble_dock_*'))
    ds = [d for d in ds if (d/'lesion_dock_poses.csv').exists() and (d/'frames').is_dir()]
    if not ds: raise SystemExit('FAIL: no 23_lesion_ensemble_dock_*/{lesion_dock_poses.csv,frames} found')
    return ds[-1]

def parse_modes(poses_path):
    blocks=[]; cur=None
    for l in Path(poses_path).read_text().splitlines():
        if l.startswith('MODEL'): cur=[l]
        elif l.startswith('ENDMDL'):
            if cur is not None: cur.append(l); blocks.append('\n'.join(cur)+'\n'); cur=None
        elif cur is not None: cur.append(l)
    if not blocks:                      # some pose files have no MODEL wrappers (single pose)
        blocks=[Path(poses_path).read_text()]
    return blocks

def frame_heavy(frame_pdb):
    res={}
    for l in Path(frame_pdb).read_text().splitlines():
        if not l.startswith(('ATOM  ','HETATM')): continue
        nm=l[12:16].strip(); ch=l[21]
        if nm.startswith('H') or nm[:1].isdigit(): continue
        try: rid=int(l[22:26])
        except ValueError: continue
        res.setdefault((ch,rid),[]).append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return res

def pose_heavy(block):
    xyz=[]
    for l in block.splitlines():
        if l.startswith(('ATOM  ','HETATM')):
            nm=l[12:16].strip()
            if nm.startswith('H') or nm[:1].isdigit(): continue
            xyz.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return np.array(xyz,float)

def contacts(block, fres, cut=4.5):
    lig=pose_heavy(block); near=[]
    if lig.size==0: return near,False,False
    for (ch,rid),cs in fres.items():
        c=np.array(cs,float)
        if np.sqrt(((lig[:,None,:]-c[None,:,:])**2).sum(-1)).min()<=cut: near.append('%s:%d'%(ch,rid))
    near.sort(key=lambda s:(s[0],int(s.split(':')[1])))
    hitB=any(x.startswith('B:') and int(x.split(':')[1]) in B_LES for x in near)
    hitA=any(x.startswith('A:') and int(x.split(':')[1]) in A_LES for x in near)
    return near, hitB, hitA

def jacc(a,b):
    a,b=set(a),set(b)
    return len(a&b)/len(a|b) if (a and b) else 0.0

def read_csv(ens):
    import csv
    rows=[]
    for r in csv.DictReader(open(ens/'lesion_dock_poses.csv')):
        if r['ligand']!=LIGKEY or r['vina_score'] in ('','nan'): continue
        rows.append(dict(frame_ps=int(r['frame_ps']), mode=int(r['mode']), score=float(r['vina_score']),
                         d_his=float(r['d_lig_his361']), d_asp=float(r['d_lig_asp408'])))
    rows.sort(key=lambda r:r['score'])
    return rows

def select():
    ens=ens_dir(); SCREEN.mkdir(parents=True, exist_ok=True)
    print('ensemble: %s'%ens, flush=True)
    rows=read_csv(ens); picks=[]
    print('scanning top %d of %d Ro poses for distinct geometries...'%(NTOP,len(rows)), flush=True)
    for r in rows[:NTOP]:
        fdir=ens/'frames'/('f_%06d'%r['frame_ps'])
        fc=fdir/'frame_chained.pdb'; pp=fdir/('%s/poses.pdbqt'%LIGKEY)
        if not (fc.exists() and pp.exists()): continue
        blocks=parse_modes(pp)
        if r['mode']>len(blocks): continue
        block=blocks[r['mode']-1]
        near,hitB,hitA=contacts(block, frame_heavy(fc))
        if any(jacc(near,p['contacts'])>=DEDUP_JACCARD for p in picks): continue
        pf=SCREEN/('pose_%dns_m%d.pdbqt'%(r['frame_ps'],r['mode'])); pf.write_text(block)
        picks.append(dict(frame_ps=r['frame_ps'], mode=r['mode'], score=r['score'], d_his=r['d_his'],
                          d_asp=r['d_asp'], bridges=bool(hitB and hitA), contacts=near,
                          pose=str(pf), frame=str(fc)))
        if len(picks)>=NPICK: break
    for i,p in enumerate(picks,1): p['rank']=i; p['tag']='ens%d_%dns_m%d'%(i,p['frame_ps'],p['mode'])
    MANIFEST.write_text(json.dumps(dict(ensemble=str(ens), ligand_resname=LIG_RESNAME, picks=picks), indent=2, default=str))
    print('\n=== %d DISTINCT top lesion poses (full ensemble, raw score, no arm filter) ==='%len(picks), flush=True)
    print('rank frame    mode   Vina  dHis361 dAsp408  bridgeB&A  type', flush=True)
    for p in picks:
        typ='cross-lesion bridge' if p['bridges'] else ('His361 pocket' if p['d_his']<p['d_asp'] else 'Asp408 side')
        print('  %-2d %6dns  m%-2d %6.2f  %6.2f %7.2f   %-4s   %s'%(p['rank'],p['frame_ps'],p['mode'],
              p['score'],p['d_his'],p['d_asp'],'YES' if p['bridges'] else 'no',typ), flush=True)
    print('\nmanifest -> %s'%MANIFEST, flush=True)
    print('>>> review the spread (strong pocket binders + bridgers, distinct frames); then --build.', flush=True)

def build():
    man=json.loads(MANIFEST.read_text()); picks=man['picks']
    B.STAGES=[('em',50000,1000),('nvt',100000,1000),('npt',250000,1000),('npt_weak',250000,100),('md_20ns',10000000,0)]
    B.POCKET['LESION_WIDE']={'B':set(B_LES),'A':set(A_LES)}
    B.SIGCHK['LESION_WIDE']=lambda near: True
    for p in picks:
        work=SCREEN/p['tag']
        if (work/'prep'/'em.tpr').exists(): print('%s built, skip'%p['tag'],flush=True); continue
        work.mkdir(exist_ok=True)
        print('\n=== build %s (frame %dns m%d, Vina %.2f, %s) ==='%(p['tag'],p['frame_ps'],p['mode'],p['score'],
              'bridge' if p['bridges'] else 'pocket'), flush=True)
        cfg=dict(lig=LIG_RESNAME, mol=LIG_RESNAME, nlig=LIG_NLIG, site='LESION_WIDE', fr=p['frame_ps']//1000, dock=Path(p['pose']), recon=LIG_RECON)
        B.make_shared(work, LIG_RESNAME); B.DUMP_PS=p['frame_ps']
        prot=B.extract_align(work, Path(p['frame']))            # align gmx@frame to the ensemble frame_chained.pdb
        names,el,ligxyz=B.place_lig(cfg, work, prot)
        nsol=B.write_complex(work, prot, cfg, names, el, ligxyz)
        B.prep(work, cfg, nsol)
        (work/'build.json').write_text(json.dumps({k:p[k] for k in ('tag','frame_ps','mode','score','bridges','contacts')}, indent=2, default=str))
    print('\nENSEMBLE SCREEN BUILD DONE under %s'%SCREEN, flush=True)

def configure(ligand):
    global LIGKEY, LIG_RESNAME, LIG_NLIG, LIG_RECON, SCREEN, MANIFEST
    L=LIGS[ligand]; LIGKEY=L['key']; LIG_RESNAME=L['resname']; LIG_NLIG=L['nlig']; LIG_RECON=L['recon']
    SCREEN=B.P3/'07_ligand_md'/('lesion_ens_screen_%s_20261026'%ligand)
    MANIFEST=SCREEN/'screen_manifest.json'

def main():
    ap=argparse.ArgumentParser(); g=ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--select',action='store_true'); g.add_argument('--build',action='store_true')
    ap.add_argument('--ligand', choices=list(LIGS), default='Ro')
    a=ap.parse_args(); configure(a.ligand)
    print('ligand: %s (resname %s, %d atoms, recon=%s) | screen dir: %s'%(a.ligand,LIG_RESNAME,LIG_NLIG,LIG_RECON,SCREEN), flush=True)
    select() if a.select else build()

if __name__=='__main__': main()
