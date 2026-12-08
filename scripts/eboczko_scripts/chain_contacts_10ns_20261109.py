import os,glob,warnings,collections,numpy as np
warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance
CB="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds"
B="/home/rad/Desktop/claude_out"
APREP="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep"
STR=10; CUT=4.5
def hin(k):
    p=sorted(glob.glob(CB+"/"+k+"_S2_142_*"),key=os.path.getmtime)[-1]+"/prep"
    return (k, p+"/md_50ns.tpr", p+"/md_50ns.xtc", B+"/fda_%s_S2_142/holo/full_protein_B_vs_AC/reference.pdb"%k)
RUNS=[hin(k) for k in ("NIL","ZAV","SOR","BIL","ENT","LAR","REV","IMT")]
aref=B+"/fda_NIL_S2_142/apo/full_protein_B_vs_AC/reference.pdb"
RUNS.append(("APO", aref, APREP+"/protfull_ext.xtc", aref))
def run(label,tpr,xtc,ref,lf):
    try:
        r=mda.Universe(ref); N=r.atoms.n_atoms; ra=r.atoms
        u=mda.Universe(tpr,xtc); pH=u.atoms[:N].select_atoms("prop mass > 2.0"); gi=pH.ix
        chain=np.array([ra[g].chainID for g in gi]); resid=np.array([int(ra[g].resid) for g in gi])
        mask={c:np.where(chain==c)[0] for c in "ABC"}
        nfr=collections.Counter(); uq=collections.defaultdict(lambda:collections.defaultdict(set)); t0=None
        for ts in u.trajectory[::STR]:
            if t0 is None:t0=ts.time
            b=int((ts.time-t0)//10000); nfr[b]+=1; pos=pH.positions; box=ts.dimensions
            for p1,p2,nm in [("A","B","AB"),("A","C","AC"),("B","C","BC")]:
                i1,i2=mask[p1],mask[p2]
                if not len(i1) or not len(i2): continue
                for a,c in capped_distance(pos[i1],pos[i2],CUT,box=box)[0]:
                    uq[b][nm].add((resid[i1[a]],resid[i2[c]]))
        print("\n==== %s : unique inter-chain residue pairs <%.1fA (10ns) ===="%(label,CUT),file=lf)
        print(" bin(ns)   A-B   A-C   B-C",file=lf)
        for b in sorted(nfr):
            print(" %3d-%-3d  %4d  %4d  %4d"%(b*10,b*10+10,len(uq[b]['AB']),len(uq[b]['AC']),len(uq[b]['BC'])),file=lf)
    except Exception as e:
        import traceback; print("[%s] ERR %s"%(label,e),file=lf); traceback.print_exc(file=lf)
if __name__=="__main__":
    p=B+"/chain_contacts_10ns.txt"
    with open(p,"w") as lf:
        for row in RUNS: run(*row,lf); lf.flush()
    print("DONE",p)
