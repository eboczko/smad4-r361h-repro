#!/usr/bin/env python3
"""Generalized matched-pair MM/GBSA + Arg268 contact readout for ONE holo/apo pair.
Clones the validated score_cap019/score_s2 prep+namelist, parameterized by ligand and by the two
prep dirs (holo and its matched apo, which may be a shared site apo from another build).

    python3 score_pair.py --holo-prep <build/.../prep> --apo-prep <build/.../prep> \
        --lig GOP --nlig 60 --label GOP_S1_178 --out <dir> [--contact-script ~/Desktop/contact_network.py]

Produces <out>/{holo,apo}/full_protein_B_vs_AC/FINAL_RESULTS_MMPBSA.dat, a VERDICT.txt with ddG,
and (if contact-script given) runs the Arg268 contact analysis on the prepared protein trajectories.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
import argparse, math, re, subprocess, sys
from pathlib import Path
import numpy as np, MDAnalysis as mda

GMX='/usr/local/gromacs2025.4/bin/gmx'; GMXD='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/06_docking/16_two_candidate_hydrogen_check/double_build_20260923_114409_042863/install/bin/gmx_d'
GB='/home/rad/miniconda3/envs/gmxmpbsa'
WIN_B=20000; WIN_E=100000; NFRAMES=801; DT=100  # set in main()
NAMELIST='GOP@S matched\n&general\n startframe=1,endframe=%d,interval=%d,temperature=310,PBRadii=3,\n/\n&gb\n igb=5,intdiel=1.0,extdiel=78.5,saltcon=0.15,\n/\n'

def need(x,m):
    if not x: raise SystemExit('FAIL: '+m)
def gmx(): return GMXD if Path(GMXD).exists() else GMX
def mean(p):
    m=re.search(r'^(?:ΔTOTAL|DELTA TOTAL)\s+([-+\d.eE]+)',Path(p).read_text(),re.M); need(m,'no ΔTOTAL '+str(p)); return float(m[1])
def ndx(p,groups):
    t=''
    for n,ids in groups:
        ids=list(map(int,ids)); t+='[ %s ]\n'%n+'\n'.join(' '.join(map(str,ids[i:i+15])) for i in range(0,len(ids),15))+'\n'
    Path(p).write_text(t)
def itp_names(p):
    out=[]; sec=''
    for l in Path(p).read_text().splitlines():
        s=l.split(';')[0].strip()
        if s.startswith('['): sec=s.strip('[] ').strip(); continue
        if sec=='atoms' and s and s[0].isdigit(): out.append(s.split()[4])
    return out

def prep_and_score(tag, prepdir, is_holo, lig, nlig, out, run, tbase):
    src=Path(prepdir); job=out/tag; job.mkdir(parents=True,exist_ok=True)
    u=mda.Universe(str(src/(tbase+'.tpr'))); sh=src/'shared'
    off=0; chains=[]
    for c in 'ABC':
        n=len(itp_names(sh/('chain_%s.itp'%c))); chains.append(np.arange(off,off+n)); off+=n
    need(off==9676,'protein %d'%off)
    drug=u.select_atoms('resname '+lig).indices
    need(len(drug)==(nlig if is_holo else 0),'ligand %d != %d'%(len(drug), nlig if is_holo else 0))
    abc=np.arange(off); full=np.arange(off+len(drug)); ac=np.concatenate((chains[0],chains[2])); b=chains[1]
    sets=[('ALL',full+1),('B',b+1),('AC',ac+1),('ABC',abc+1)]
    d=job/'solute'; d.mkdir(exist_ok=True)
    if not (d/'READY').exists():
        ndx(d/'groups.ndx',sets); xtcs=sorted(src.glob(tbase+'*.xtc')); need(len(xtcs)==1,'one xtc')
        run([gmx(),'convert-tpr','-s',src/(tbase+'.tpr'),'-n','groups.ndx','-o','complex.tpr'],d,'convert.log','0\n')
        run([gmx(),'trjconv','-s',src/(tbase+'.tpr'),'-f',xtcs[0],'-n','groups.ndx','-b',str(WIN_B),'-e',str(WIN_E),'-dt',str(DT),'-pbc','whole','-o','whole.xtc'],d,'whole.log','0\n')
        run([gmx(),'trjconv','-s','complex.tpr','-f','whole.xtc','-n','groups.ndx','-pbc','cluster','-o','analysis.xtc'],d,'cluster.log','0\n0\n')
        run([gmx(),'trjconv','-s','complex.tpr','-f','analysis.xtc','-dump',str(WIN_B),'-o','raw.pdb'],d,'ref.log','0\n')
        raw=[l for l in (d/'raw.pdb').read_text().splitlines() if l.startswith(('ATOM  ','HETATM'))]; need(len(raw)==len(full),'ref atoms')
        letters=''.join(c*len(i) for c,i in zip('ABC',chains))+'D'*len(drug)
        (d/'reference.pdb').write_text('\n'.join(l[:21]+c+l[22:] for l,c in zip(raw,letters))+'\nEND\n')
        _tp=next((p for p in (src/(tbase+'_processed.top'), src/(tbase+'_proc.top')) if p.exists()), None)
        need(_tp,'no processed top (%s_processed.top or %s_proc.top) in %s'%(tbase,tbase,src))
        top=_tp.read_text(); pos=list(re.finditer(r'^\s*\[\s*molecules\s*\]',top,re.M))[0].end()
        ent=[l.split(';')[0].split() for l in top[pos:].splitlines() if l.split(';')[0].strip()]
        exp=[['Protein_chain_'+c,'1'] for c in 'ABC']+([[lig,'1']] if is_holo else [])
        need(ent[:len(exp)]==exp,'molorder %s'%ent[:5]); (d/'topol.top').write_text(top[:pos]+'\n'+'\n'.join(' '.join(r) for r in exp)+'\n')
        (d/'READY').write_text('ok\n')
    # protein-only complex (strip drug) for the B-vs-AC partition
    if is_holo:
        prot=job/'protein'; prot.mkdir(exist_ok=True)
        if not (prot/'READY').exists():
            run([gmx(),'convert-tpr','-s',d/'complex.tpr','-n',d/'groups.ndx','-o','complex.tpr'],prot,'convert.log','3\n')
            run([gmx(),'trjconv','-s',d/'complex.tpr','-f',d/'analysis.xtc','-n',d/'groups.ndx','-o','analysis.xtc'],prot,'strip.log','3\n')
            top=(d/'topol.top').read_text(); pos=list(re.finditer(r'^\s*\[\s*molecules\s*\]',top,re.M))[-1].end()
            (prot/'topol.top').write_text(top[:pos]+'\n'+''.join('Protein_chain_%s 1\n'%c for c in 'ABC'))
            raw=[l for l in (d/'reference.pdb').read_text().splitlines() if l.startswith(('ATOM  ','HETATM')) and l[21] in 'ABC']
            (prot/'reference.pdb').write_text('\n'.join(raw)+'\nEND\n'); ndx(prot/'groups.ndx',[('ALL',abc+1),('B',b+1),('AC',ac+1)]); (prot/'READY').write_text('ok\n')
    else: prot=d
    dest=job/'full_protein_B_vs_AC'; dest.mkdir(exist_ok=True)
    if not (dest/'COMPLETE').exists():
        for fn in ('complex.tpr','analysis.xtc','reference.pdb','topol.top','groups.ndx'):
            lk=dest/fn
            if not lk.exists(): lk.symlink_to(prot/fn)
        (dest/'mmpbsa.in').write_text(NAMELIST%(NFRAMES,1))
        run(['conda','run','--no-capture-output','-p',GB,'gmx_MMPBSA','-O','-i','mmpbsa.in','-cs','complex.tpr','-cr','reference.pdb',
             '-ci','groups.ndx','-cg','1','2','-ct','analysis.xtc','-cp','topol.top','-o','FINAL_RESULTS_MMPBSA.dat','-eo','FINAL_RESULTS_MMPBSA.csv','-nogui'],dest,'analysis.log')
        need('Finalized' in (dest/'analysis.log').read_text(),'finalization'); (dest/'COMPLETE').write_text('ok\n')
    return mean(dest/'FINAL_RESULTS_MMPBSA.dat'), dest

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--holo-prep',required=True); ap.add_argument('--apo-prep',required=True)
    ap.add_argument('--lig',required=True); ap.add_argument('--nlig',type=int,required=True)
    ap.add_argument('--holo-traj-base',default='md_100ns'); ap.add_argument('--apo-traj-base',default='md_100ns')
    ap.add_argument('--win-b',type=int,default=20000); ap.add_argument('--win-e',type=int,default=100000); ap.add_argument('--dt',type=int,default=100)
    ap.add_argument('--label',default='pair'); ap.add_argument('--out',required=True)
    ap.add_argument('--contact-script',default=str(Path(__file__).resolve().parent/'contact_network.py'))
    a=ap.parse_args(); out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    global WIN_B,WIN_E,NFRAMES,DT
    WIN_B,WIN_E,DT=a.win_b,a.win_e,a.dt; NFRAMES=(WIN_E-WIN_B)//DT+1
    try: os.nice(10)
    except OSError: pass
    def run(args,cwd,log,stdin=None):
        r=subprocess.run(list(map(str,args)),cwd=cwd,input=stdin,text=True,stdout=(cwd/log).open('w'),stderr=subprocess.STDOUT)
        if r.returncode: raise SystemExit('cmd failed: '+str(cwd/log))
    h,hd=prep_and_score('holo',a.holo_prep,True,a.lig,a.nlig,out,run,a.holo_traj_base)
    p,pd=prep_and_score('apo',a.apo_prep,False,a.lig,a.nlig,out,run,a.apo_traj_base)
    dd=h-p
    lines=['=== %s matched MM/GBSA (protein_B_vs_AC, %g-%g ns) ==='%(a.label,WIN_B/1000,WIN_E/1000),
           'holo %s   = %.2f kcal/mol'%(a.lig,h),'apo         = %.2f kcal/mol'%p,
           'ddG = holo - apo = %+.2f kcal/mol'%dd,'RESTORE' if dd<0 else 'NO RESTORE (ligand does not strengthen the interface)']
    (out/'VERDICT.txt').write_text('\n'.join(lines)); print('\n'.join(lines),flush=True)
    cs=Path(a.contact_script)
    if cs.exists():
        subprocess.run(['/home/rad/miniconda3/envs/md_tools/bin/python3',str(cs),'--holo',str(hd),'--apo',str(pd),
                        '--label',a.label,'--out',str(out/'contacts')],stdout=(out/'contact.log').open('w'),stderr=subprocess.STDOUT)
        print('contact analysis -> %s'%(out/'contacts'),flush=True)
    (out/'COMPLETE').write_text('ok\n')

if __name__=='__main__': main()
