#!/usr/bin/env python3
"""Per-residue MM/GBSA decomposition of LIGAND binding -- cross-checks whether contact frequency
tracks energetic contribution. Reuses the prepared complex from a score_pair holo/solute dir
(protein+ligand, no water). Partition: protein (receptor) vs ligand; idecomp=1 (per-residue);
prints residues within 4 A of the ligand (same cutoff as the contact analysis).

    /home/rad/miniconda3/envs/gmxmpbsa/bin/python3 decomp_lig_20261024.py \
        --solute ~/Desktop/claude_out/score_CAP_S1_178_092423/holo/solute \
        --lig CAP --out ~/Desktop/claude_out/decomp_CAP_S1
(run it backgrounded via setsid nohup; it is CPU-only, ~1 h)
"""
import argparse, subprocess
from pathlib import Path

GB='/home/rad/miniconda3/envs/gmxmpbsa'
NML=('decomp lig-vs-protein\n&general\n startframe=1,endframe=801,interval=4,temperature=310,PBRadii=3,\n/\n'
     '&gb\n igb=5,intdiel=1.0,extdiel=78.5,saltcon=0.15,\n/\n'
     '&decomp\n idecomp=1,dec_verbose=0,print_res="within 4",\n/\n')

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--solute',required=True); ap.add_argument('--lig',required=True); ap.add_argument('--out',required=True)
    a=ap.parse_args()
    sol=Path(a.solute); out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    for fn in ('complex.tpr','analysis.xtc','topol.top','reference.pdb'):
        if not (sol/fn).exists(): raise SystemExit('FAIL: missing %s in %s'%(fn,sol))
    # protein (receptor) vs ligand atom indices, by order in reference.pdb (== complex.tpr order)
    rec=[]; lig=[]; k=0
    for l in Path(sol/'reference.pdb').read_text().splitlines():
        if l.startswith(('ATOM  ','HETATM')):
            k+=1
            (lig if l[17:20].strip()==a.lig else rec).append(k)
    if not lig: raise SystemExit('FAIL: no %s atoms in reference.pdb'%a.lig)
    def grp(n,v): return '[ %s ]\n'%n+'\n'.join(' '.join(map(str,v[i:i+15])) for i in range(0,len(v),15))+'\n'
    (out/'rl.ndx').write_text(grp('REC',rec)+grp('LIG',lig))
    (out/'mmpbsa.in').write_text(NML)
    for fn in ('complex.tpr','analysis.xtc','topol.top','reference.pdb'):
        if not (out/fn).exists(): (out/fn).symlink_to(sol/fn)
    cmd=['conda','run','--no-capture-output','-p',GB,'gmx_MMPBSA','-O','-i','mmpbsa.in',
         '-cs','complex.tpr','-cr','reference.pdb','-ci','rl.ndx','-cg','0','1','-ct','analysis.xtc',
         '-cp','topol.top','-o','FINAL_RESULTS_MMPBSA.dat','-eo','FINAL_RESULTS.csv',
         '-do','FINAL_DECOMP.dat','-deo','FINAL_DECOMP.csv','-nogui']
    print('decomp: %d receptor + %d ligand (%s) atoms; running gmx_MMPBSA...'%(len(rec),len(lig),a.lig),flush=True)
    r=subprocess.run(cmd,cwd=out,stdout=open(out/'decomp.log','w'),stderr=subprocess.STDOUT)
    log=(out/'decomp.log').read_text()
    if r.returncode or 'Finalized' not in log: raise SystemExit('FAIL: decomp did not finish -- see %s'%(out/'decomp.log'))
    print('DONE -> %s  (per-residue table: FINAL_DECOMP.dat / .csv)'%out,flush=True)

if __name__=='__main__': main()
