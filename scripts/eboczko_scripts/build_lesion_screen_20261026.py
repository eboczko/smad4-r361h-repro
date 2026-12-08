#!/usr/bin/env python3
"""Lesion POSE SCREEN builder — test whether ANY top-scoring Ro pose bridges the R361H lesion in MD,
dropping the arm->Asp408 filter (that presupposed direct Arg361 mimicry; Ro may link the lesion through
different residues). Docks Ro into a WIDE lesion box (both faces, not Asp408-centered) on 3 receptor
conformations, pools the modes, picks the top N by raw Vina score, and builds each as a 20 ns holo.

Reuses the PROVEN build_campaign_20261024 machinery (dock/extract_align/place_lig/write_complex/prep) —
same code that built Ro_LESION_162 cleanly — so only the box, the pose selection and the 20 ns stages
are new. CPU-only / GPU-free; ends at em.tpr per system.

  # STEP 1 — dock + select (docks 3 frames, writes manifest, prints the 5 picks; NO build):
  /home/rad/miniforge3/envs/vina/bin/python3 build_lesion_screen_20261026.py --select

  # STEP 2 — build the 5 picked poses (reads the manifest; GPU-free, ends at em.tpr each):
  /home/rad/miniforge3/envs/vina/bin/python3 build_lesion_screen_20261026.py --build
"""
import argparse, datetime, json, sys
from pathlib import Path
import numpy as np

SCRIPTS = Path('/home/rad/Desktop/eboczko/scripts')
sys.path.insert(0, str(SCRIPTS))
import build_campaign_20261024 as B          # proven: dock, extract_align, place_lig, write_complex, prep, make_shared

FRAMES = [142, 162, 178]        # receptor conformations with ready receptor.pdbqt/frame.pdb
NMODES_PER_FRAME = 10           # consider the best 10 modes from each frame, then dedupe
NPICK = 5                      # final number of DISTINCT systems to build
DEDUP_JACCARD = 0.7            # drop a pose whose lesion-contact set overlaps a picked one by >= this
RO_DOCK = B.LIT/'site_discovery_v1/inputs/RO_31_8220_p001.pdbqt'
SCREEN = B.P3/'07_ligand_md'/'lesion_pose_screen_20261026'
MANIFEST = SCREEN/'screen_manifest.json'

# WIDE lesion box: both faces of the His361(B)<->Asp408(A) lesion, generous, NO arm bias.
# (residues taken from the residues Ro actually brushed in the lesion contact run, both chains)
B.POCKET['LESION_WIDE'] = {'B': {349,351,353,355,359,361,363,385,388},
                           'A': {405,406,408,409,410,412,413,414}}
# signature here is REPORT-ONLY (write_complex just prints it; it never vetoes a pose)
B.SIGCHK['LESION_WIDE'] = lambda near: ('B:361' in near) and ('A:408' in near)
# 20 ns production (vs the 100 ns campaign); equilibration identical to the proven build
B.STAGES = [('em',50000,1000),('nvt',100000,1000),('npt',250000,1000),('npt_weak',250000,100),
            ('md_20ns',10000000,0)]

def parse_modes(poses_path):
    """Return [(score, block_text), ...] in file order (Vina writes best-first)."""
    blocks=[]; cur=None; score=None
    for l in Path(poses_path).read_text().splitlines():
        if l.startswith('MODEL'): cur=[l]; score=None
        elif l.startswith('REMARK VINA RESULT'):
            try: score=float(l.split(':')[1].split()[0])
            except (IndexError,ValueError): score=None
            if cur is not None: cur.append(l)
        elif l.startswith('ENDMDL'):
            if cur is not None: cur.append(l); blocks.append((score,'\n'.join(cur)+'\n')); cur=None
        elif cur is not None: cur.append(l)
    return blocks

def frame_heavy(frame_pdb):
    """{(chain,resid):[xyz,...]} heavy atoms from frame.pdb, lesion region only (for the contact print)."""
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
    hitB=any(x.startswith('B:') for x in near); hitA=any(x.startswith('A:') for x in near)
    return near, hitB, hitA

def jacc(a,b):
    a,b=set(a),set(b)
    return len(a&b)/len(a|b) if (a and b) else 0.0

def select(redock=False):
    SCREEN.mkdir(parents=True, exist_ok=True)
    pool=[]
    for f in FRAMES:
        wd=SCREEN/('dock_%dns'%f); wd.mkdir(exist_ok=True)
        poses=wd/'poses.pdbqt'; frame=B.RECEP/('%dns'%f)/'frame.pdb'
        if redock or not poses.exists():
            cfg=dict(lig='R31', mol='R31', nlig=57, site='LESION_WIDE', fr=f, dock=RO_DOCK, recon=None)
            poses, frame = B.dock(cfg, wd)
        else:
            print('reuse existing dock %dns -> %s'%(f,poses), flush=True)
        fres=frame_heavy(frame)
        for m,(score,block) in enumerate(parse_modes(poses)[:NMODES_PER_FRAME], 1):
            pf=wd/('pose_m%d.pdbqt'%m); pf.write_text(block)
            near,hitB,hitA=contacts(block,fres)
            pool.append(dict(score=score, frame=f, mode=m, pose=str(pf),
                             bridges=bool(hitB and hitA), contacts=near))
    pool.sort(key=lambda r:(r['score'] if r['score'] is not None else 0.0))
    # greedy: keep a pose only if its lesion-contact set is DISTINCT from every pose already picked
    picks=[]
    for r in pool:
        if any(jacc(r['contacts'], p['contacts'])>=DEDUP_JACCARD for p in picks): continue
        picks.append(r)
        if len(picks)>=NPICK: break
    print('\npooled %d modes over %d frames -> %d distinct (Jaccard<%.2f)'%(len(pool),len(FRAMES),len(picks),DEDUP_JACCARD), flush=True)
    for i,p in enumerate(picks,1): p['rank']=i; p['tag']='pose%d_%dns_m%d'%(i,p['frame'],p['mode'])
    MANIFEST.write_text(json.dumps(dict(frames=FRAMES, box=B.POCKET['LESION_WIDE'].__repr__(),
        ligand='R31 (Ro, 57)', picks=picks), indent=2, default=str))
    print('\n=== TOP %d lesion poses (wide box, NO arm filter) ==='%NPICK, flush=True)
    print('rank  frame  mode   Vina   bridgesB&A  lesion contacts (<=4.5A)', flush=True)
    for p in picks:
        print('  %-3d  %4dns  m%-2d  %6.2f   %-5s   %s'%(p['rank'],p['frame'],p['mode'],
              p['score'] if p['score'] is not None else float('nan'),
              'YES' if p['bridges'] else 'no', ' '.join(p['contacts'])), flush=True)
    print('\nmanifest -> %s'%MANIFEST, flush=True)
    print('>>> eyeball the 5: are they geometrically DIVERSE (different contact sets) and do any bridge', flush=True)
    print('    B&A? Then run with --build. If all 5 are near-duplicates, tell me and we widen frames.', flush=True)

def build():
    man=json.loads(MANIFEST.read_text()); picks=man['picks']
    for p in picks:
        work=SCREEN/p['tag']
        if (work/'prep'/'em.tpr').exists(): print('%s already built, skip'%p['tag'], flush=True); continue
        work.mkdir(exist_ok=True)
        print('\n=== build %s (frame %dns, mode %d, Vina %.2f) ==='%(p['tag'],p['frame'],p['mode'],p['score']), flush=True)
        cfg=dict(lig='R31', mol='R31', nlig=57, site='LESION_WIDE', fr=p['frame'], dock=Path(p['pose']), recon=None)
        B.make_shared(work, 'R31')
        B.DUMP_PS = p['frame']*1000                              # extract_align reads this module global
        frame = B.RECEP/('%dns'%p['frame'])/'frame.pdb'
        prot = B.extract_align(work, frame)
        names, el, ligxyz = B.place_lig(cfg, work, prot)
        nsol = B.write_complex(work, prot, cfg, names, el, ligxyz)
        B.prep(work, cfg, nsol)
        (work/'build.json').write_text(json.dumps(dict(tag=p['tag'], **{k:p[k] for k in ('frame','mode','score','bridges','contacts')}, nsolute=nsol), indent=2, default=str))
    print('\nSCREEN BUILD DONE. em.tpr compiled for %d poses under %s'%(len(picks),SCREEN), flush=True)
    print('>>> verify each printed "clashes ~0 ... em.tpr OK"; then arm run_lesion_screen_20261026.py', flush=True)

def main():
    ap=argparse.ArgumentParser(); g=ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--select', action='store_true'); g.add_argument('--build', action='store_true')
    ap.add_argument('--redock', action='store_true', help='force re-dock even if poses.pdbqt exists')
    a=ap.parse_args()
    if a.select: select(redock=a.redock)
    else: build()

if __name__=='__main__': main()
