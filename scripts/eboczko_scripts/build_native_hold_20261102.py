#!/usr/bin/env python3
"""Native-seed hold test: R361H+Ro@S2 (holo) + matched apo, seeded from the NATIVE (pre-collapse)
mutant interface (04_R361H/production @ t=0) instead of the collapsed 142 ns frame. Reuses
build_campaign_20261024 verbatim (dock/place/solvate/prep); only repoints the receptor source.
Run: /home/rad/miniforge3/envs/vina/bin/python3 build_native_hold_20261102.py   (CPU only, no GPU)"""
import importlib.util, datetime, json
from pathlib import Path
SC='/home/rad/Desktop/eboczko/scripts/build_campaign_20261024.py'
spec=importlib.util.spec_from_file_location('bc', SC)
BC=importlib.util.module_from_spec(spec); spec.loader.exec_module(BC)
P3=BC.P3
# native seed: mutant production @ t=0 (pre-collapse), NOT the collapsed 100-200 ns segment
BC.SRC_TPR = P3/'04_R361H/production/md_100ns.tpr'
BC.SRC_XTC = P3/'04_R361H/production/md_100ns.xtc'
BC.DUMP_PS = 0
NATIVE_REF = P3/'06_docking/22_wt_vs_mut_dock/receptors/mut/0ns/frame.pdb'

def build(name, cfg, apo_frame=None):
    ts=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    work=P3/'07_ligand_md/campaign_builds'/('%s_%s'%(name,ts)); work.mkdir(parents=True)
    print('\n=== build %s -> %s ==='%(name,work), flush=True)
    BC.make_shared(work, cfg.get('lig'))
    if cfg.get('lig'):
        poses,frame=BC.dock(cfg, work); cfg['dock']=poses
        prot=BC.extract_align(work, frame)
        names,el,ligxyz=BC.place_lig(cfg, work, prot)
        nsol=BC.write_complex(work, prot, cfg, names, el, ligxyz)
    else:
        prot=BC.extract_align(work, apo_frame)
        nsol=BC.write_complex(work, prot, cfg)
    BC.prep(work, cfg, nsol)
    (work/'build.json').write_text(json.dumps(dict(system=name,work=str(work),nsolute=nsol,
        src=str(BC.SRC_XTC),dump_ps=BC.DUMP_PS,ref=str(apo_frame or 'dock')),indent=2))
    print('BUILD DONE: %s  (nsolute=%d)'%(work,nsol), flush=True)
    return work

holo=build('Ro_S2_native', dict(lig='R31', mol='R31', nlig=57, site='S2', fr=0,
    dock=BC.LIT/'site_discovery_v1/inputs/RO_31_8220_p001.pdbqt', recon=None))
apo =build('apo_S2_native', dict(lig=None, site='S2', fr=0), apo_frame=NATIVE_REF)
print('\nBOTH BUILDS DONE.\n holo: %s\n apo : %s'%(holo,apo), flush=True)
print('>>> verify each: "Ca gmx->frame RMSD" < 1.0, clashes ~0, S2 signature True, em.tpr present.', flush=True)
