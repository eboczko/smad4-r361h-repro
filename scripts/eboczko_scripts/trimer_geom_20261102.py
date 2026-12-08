#!/usr/bin/env python3
"""MH2 trimer quaternary geometry: superpose SMAD4-B onto WT mean, measure SMAD3-A/-C displacement.
PBC-robust: unwrap each chain, then min-image each SMAD3 subunit COM onto SMAD4-B per frame."""
import numpy as np
import MDAnalysis as mda
from MDAnalysis import transformations as trans
L='/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300'
MM=L+'/05_analysis/mmpbsa_gb_pairwise_20_100ns'; LMD=L+'/07_ligand_md'
S2A=LMD+'/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep'
S2H=LMD+'/campaign_builds/Ro_S2_142_20261021_174412/prep'
SYS=[('WT',MM+'/03_wt/_GMXMMPBSA_COM.pdb',MM+'/03_wt/COM_traj_0.xtc','pdb',None,None,2),
     ('mut',MM+'/04_R361H/_GMXMMPBSA_COM.pdb',MM+'/04_R361H/COM_traj_0.xtc','pdb',None,None,2),
     ('S2apo',S2A+'/md_100ns.tpr',S2A+'/md_100ns.xtc','tpr',100000,200000,10),
     ('S2holo',S2H+'/md_100ns.tpr',S2H+'/md_100ns.xtc','tpr',100000,200000,10)]
def kabsch(P,Q):
    pc=P-P.mean(0); qc=Q-Q.mean(0); U,S,Vt=np.linalg.svd(pc.T@qc); d=np.sign(np.linalg.det(Vt.T@U.T))
    R=Vt.T@np.diag([1,1,d])@U.T; return R, Q.mean(0)-R@P.mean(0)
def ca(u):
    return [s.atoms.select_atoms('name CA') for s in [x for x in u.segments if len(x.residues)>30][:3]]
def collect(topo,traj,kind,tb,te,st):
    u=mda.Universe(topo,traj); cas=ca(u)
    if kind=='tpr':
        prot=cas[0].residues.atoms+cas[1].residues.atoms+cas[2].residues.atoms
        u.trajectory.add_transformations(trans.unwrap(prot))
    A=[];B=[];C=[]
    for ts in u.trajectory[::st]:
        if tb is not None and ts.time<tb: continue
        if te is not None and ts.time>te: break
        a=cas[0].positions.copy(); b=cas[1].positions.copy(); c=cas[2].positions.copy()
        box=ts.dimensions[:3]
        if np.all(box>1):
            a=a-np.round((a.mean(0)-b.mean(0))/box)*box
            c=c-np.round((c.mean(0)-b.mean(0))/box)*box
        A.append(a);B.append(b);C.append(c)
    return np.array(A),np.array(B),np.array(C)
def main():
    data={}
    for name,topo,traj,kind,tb,te,st in SYS:
        A,B,C=collect(topo,traj,kind,tb,te,st); data[name]=(A,B,C)
        print('[%s] frames=%d  CA A/B/C=%d/%d/%d'%(name,len(A),A.shape[1],B.shape[1],C.shape[1]))
    wA,wB,wC=data['WT']; refA,refB,refC=wA.mean(0),wB.mean(0),wC.mean(0)
    print('\nSMAD3 subunit displacement vs WT after superposing SMAD4-B (CA RMSD, A):')
    print('  %-7s %9s %9s'%('system','SMAD3-A','SMAD3-C'))
    for name in ('WT','mut','S2apo','S2holo'):
        A,B,C=data[name]; da=[];dc=[]
        for i in range(len(B)):
            R,t=kabsch(B[i],refB); a=(R@A[i].T).T+t; c=(R@C[i].T).T+t
            da.append(np.sqrt(((a-refA)**2).sum(1).mean())); dc.append(np.sqrt(((c-refC)**2).sum(1).mean()))
        print('  %-7s %8.2f  %8.2f'%(name,np.mean(da),np.mean(dc)))
if __name__=='__main__': main()
