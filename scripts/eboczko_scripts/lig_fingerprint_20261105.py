import sys,os,glob,warnings,collections,numpy as np
warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance, distance_array
CB="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds"
O="/home/rad/Desktop/claude_out"
nb=lambda k:sorted(glob.glob(CB+"/"+k+"_S2_142_*"),key=os.path.getmtime)[-1]+"/prep"
def run(k):
    P=nb(k); tpr=P+"/md_50ns.tpr"; xtc=P+"/md_50ns.xtc"
    ref=mda.Universe(O+"/fda_%s_S2_142/holo/full_protein_B_vs_AC/reference.pdb"%k); N=ref.atoms.n_atoms
    u=mda.Universe(tpr,xtc); prot=u.atoms[:N]; protH=prot.select_atoms("prop mass > 2.0")
    gi=protH.ix; ra=ref.atoms
    key=[(ra[g].chainID,int(ra[g].resid)) for g in gi]
    nm =np.array([ra[g].name for g in gi]); rn=np.array([ra[g].resname for g in gi])
    rname={key[i]:rn[i] for i in range(len(key))}; keyA=np.array(key,dtype=object)
    lig=u.select_atoms("resname %s and prop mass > 2.0"%k)
    if not len(lig): print(k,"NO LIGAND (resname %s)"%k); return
    guan=np.array([key[i]==('C',288) and nm[i] in ('NE','NH1','NH2') for i in range(len(key))])
    acid=np.array([rn[i] in ('ASP','GLU') and nm[i] in ('OD1','OD2','OE1','OE2') for i in range(len(key))])
    acidkey=keyA[acid]
    t0=None; occ=collections.defaultdict(lambda:collections.defaultdict(int)); nfr=collections.Counter(); part=collections.Counter(); pd=[]
    for ts in u.trajectory[::10]:
        if t0 is None:t0=ts.time
        b=int((ts.time-t0)//10000); nfr[b]+=1
        pr=capped_distance(lig.positions,protH.positions,4.0,box=ts.dimensions)[0]
        for pi in (np.unique(pr[:,1]) if len(pr) else []): occ[b][tuple(keyA[pi])]+=1
        if guan.any() and acid.any():
            d=distance_array(protH.positions[guan],protH.positions[acid],box=ts.dimensions).min(0)
            j=int(d.argmin())
            if d[j]<4.0: part[tuple(acidkey[j])]+=1; pd.append(d[j])
    bins=sorted(nfr); allres=sorted({rk for b in occ for rk,c in occ[b].items() if c/nfr[b]>0.4})
    print("\n===== %s : ligand contacts (%% frames <4.0A) ====="%k)
    print("  res         "+" ".join("%4d-%-2d"%(b*10,b*10+10) for b in bins))
    for rk in allres:
        print("  %s%-4d %-3s "%(rk[0],rk[1],rname.get(rk,''))+" ".join("%5.0f"%(100*occ[b].get(rk,0)/nfr[b]) for b in bins))
    tot=sum(nfr.values())
    print("  Arg288C real carboxylate partner:", ", ".join("%s%d %s %.0f%% (%.1fA)"%(r[0],r[1],rname.get(r,'?'),100*c/tot,np.mean(pd)) for r,c in part.most_common(3)) or "none <4A")
for k in ("NIL","ENT","LAR"): run(k)
