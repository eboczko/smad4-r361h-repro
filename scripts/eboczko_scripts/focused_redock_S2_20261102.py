#!/usr/bin/env python3
"""Focused S2 re-dock of the full approved library: tight box on the groove core, exhaustiveness 24,
inline pose-check (S2 signature + C399), ranked. CPU-only, parallel."""
import os, glob, subprocess, csv, numpy as np, multiprocessing as mp
BASE='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300'
A=BASE+'/06_docking/21_benchmark_site_library_screen/approved_five_sites_v1'
REC=BASE+'/06_docking/20_literature_benchmarks/site_discovery_v1/inputs/receptor_160ns.pdbqt'
VINA='/home/rad/miniforge3/envs/smad_screen/bin/vina'
OUT=BASE+'/06_docking/s2_focused_redock_20261102'
CENTER=(53.237,87.762,77.452); SIZE=22.0; EXH=16; SEED=202611021
S2A={245,246,247,248,249,263,264,265,268,269,273,274,275}; S2C={231,234,236,238,243,247,249,397,399,401}
def load_rec():
    P=[];R=[]
    for l in open(REC):
        if l.startswith(('ATOM','HETATM')):
            t=l.split()
            if t and t[-1] in ('H','HD'): continue
            try: rid=int(l[22:26])
            except: continue
            P.append((float(l[30:38]),float(l[38:46]),float(l[46:54])));R.append((l[21],rid))
    return np.array(P),R
RECP,RECR=load_rec()
def best_pose(path):
    pts=[];m=0;sc=None
    for l in open(path):
        if l.startswith('MODEL'):
            m+=1
            if m>1: break
        if l.startswith('REMARK VINA RESULT') and sc is None: sc=float(l.split()[3])
        if l.startswith(('ATOM','HETATM')) and m<=1:
            t=l.split()
            if t and t[-1] in ('H','HD'): continue
            pts.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return sc,np.array(pts) if pts else None
def dock_one(lig):
    cid=os.path.basename(lig)[:-6]
    outp=OUT+'/poses/%s.pdbqt'%cid
    if not os.path.exists(outp):
        cmd=[VINA,'--receptor',REC,'--ligand',lig,'--out',outp,
             '--center_x',str(CENTER[0]),'--center_y',str(CENTER[1]),'--center_z',str(CENTER[2]),
             '--size_x',str(SIZE),'--size_y',str(SIZE),'--size_z',str(SIZE),
             '--exhaustiveness',str(EXH),'--num_modes','5','--cpu','1','--seed',str(SEED)]
        try: subprocess.run(cmd,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=900,check=True)
        except Exception: return (cid,None,0,False)
    try:
        sc,L=best_pose(outp)
        if L is None: return (cid,sc,0,False)
        d=np.sqrt(((L[:,None,:]-RECP[None,:,:])**2).sum(-1)).min(0)
        rs={RECR[i] for i in np.where(d<4.5)[0]}
        s2={(c,r) for (c,r) in rs if (c=='A' and r in S2A) or (c=='C' and r in S2C)}
        return (cid,sc,len(s2),('C',399) in s2)
    except Exception: return (cid,None,0,False)
def main():
    os.makedirs(OUT+'/poses',exist_ok=True)
    ligs=sorted(glob.glob(A+'/ligands/*.pdbqt'))
    nw=4
    print('ligands %d | cores %d | workers %d | box %.0fA exh %d'%(len(ligs),mp.cpu_count(),nw,SIZE,EXH),flush=True)
    res=[]
    with mp.Pool(nw) as pool:
        for i,r in enumerate(pool.imap_unordered(dock_one,ligs,chunksize=4)):
            res.append(r)
            if (i+1)%200==0: print('  %d/%d'%(i+1,len(ligs)),flush=True)
    name={row['variant_id']:row.get('name','') for row in csv.DictReader(open(A+'/approved_manifest.csv'))}
    res=[r for r in res if r[1] is not None]; res.sort(key=lambda x:x[1])
    with open(OUT+'/redock_results.csv','w') as fo:
        fo.write('variant,name,score,n_s2,c399,in_groove\n')
        for cid,sc,ns,c3 in res: fo.write('%s,%s,%.2f,%d,%s,%s\n'%(cid,name.get(cid,''),sc,ns,c3,ns>=4))
    ig=[r for r in res if r[2]>=4]
    print('\nTOP 25 IN-GROOVE (focused S2 re-dock):',flush=True)
    print('  %-16s %-22s %7s %4s %5s'%('variant','name','score','#S2','C399'),flush=True)
    for cid,sc,ns,c3 in ig[:25]: print('  %-16s %-22s %7.2f %4d %5s'%(cid,name.get(cid,'')[:22],sc,ns,c3),flush=True)
    print('\nDONE. ranked -> %s/redock_results.csv (%d in-groove)'%(OUT,len(ig)),flush=True)
if __name__=='__main__': main()
