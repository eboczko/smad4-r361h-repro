import sys,os,glob,warnings,collections,numpy as np
sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts'); warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance
import contact_network as CN
CB="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds"
O="/home/rad/Desktop/claude_out"
nb=lambda k:sorted(glob.glob(CB+"/"+k+"_S2_142_*"),key=os.path.getmtime)[-1]+"/prep"
def decomp(label, ref, xtc):
    if not os.path.exists(xtc): print(label,"missing"); return
    u=mda.Universe(ref,xtc); sel=CN.chain_sel(u)
    g={c:u.select_atoms("(%s) and prop mass > 2.0"%sel[c]) for c in "ABC"}
    rid={c:g[c].resids for c in "ABC"}
    t0=None; D=collections.defaultdict(lambda:collections.defaultdict(list))
    for ts in u.trajectory[::10]:
        if t0 is None:t0=ts.time
        b=int((ts.time-t0)//10000)
        for x,y in (("A","B"),("A","C"),("B","C")):
            p=capped_distance(g[x].positions,g[y].positions,4.5,box=ts.dimensions)[0]
            n=len({(rid[x][i],rid[y][j]) for i,j in p}) if len(p) else 0   # unique residue-residue pairs
            D[b][x+y].append(n)
    bins=sorted(D)
    print("\n===== %s : interface residue-pair count (<4.5A), 10ns bins ====="%label)
    print("  bin(ns) |  A-B  |  A-C  |  B-C")
    for b in bins:
        print("  %2d-%-3d | %5.0f | %5.0f | %5.0f"%(b*10,b*10+10,np.mean(D[b]['AB']),np.mean(D[b]['AC']),np.mean(D[b]['BC'])))
decomp("APO", O+"/fda_NIL_S2_142/apo/full_protein_B_vs_AC/reference.pdb", "/tmp/apo_protfull.xtc")
for k in ("NIL","ENT","LAR"):
    decomp(k, O+"/fda_%s_S2_142/holo/full_protein_B_vs_AC/reference.pdb"%k, nb(k)+"/protfull.xtc")
