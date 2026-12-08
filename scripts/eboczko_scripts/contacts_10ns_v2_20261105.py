import sys, os, glob, warnings, collections, numpy as np
sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts'); warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array, capped_distance
import contact_network as CN
def analyze(label, refpdb, xtc):
    if not (os.path.exists(refpdb) and os.path.exists(xtc)): print("\n",label,"-- missing",xtc if not os.path.exists(xtc) else refpdb); return
    u=mda.Universe(refpdb, xtc); sel=CN.chain_sel(u)
    print("\n===== %s ====="%label); pairs=[]
    for it in CN.CONTACTS:
        nm,ca,ra,cb,rb=it[0],it[1],it[2],it[3],it[4]
        ga=CN.sidechain(u,sel[ca],ra); gb=CN.sidechain(u,sel[cb],rb)
        pairs.append((nm,ga,gb)); print("  %-20s %s%d=%dat %s%d=%dat"%(nm,ca,ra,len(ga),cb,rb,len(gb)))
    Bh=u.select_atoms("(%s) and prop mass > 2.0"%sel['B']); ACh=u.select_atoms("((%s) or (%s)) and prop mass > 2.0"%(sel['A'],sel['C']))
    t0=None; D=collections.defaultdict(lambda:collections.defaultdict(list))
    for ts in u.trajectory[::10]:
        if t0 is None: t0=ts.time
        b=int((ts.time-t0)//10000)
        for nm,ga,gb in pairs:
            if len(ga) and len(gb): D[b][nm].append(distance_array(ga.positions,gb.positions,box=ts.dimensions).min())
        cp=capped_distance(Bh.positions,ACh.positions,4.5,box=ts.dimensions)[0]; D[b]['IF'].append(len(cp))
    names=[p[0] for p in pairs]
    print("  bin(ns) | "+" | ".join(n.split('-')[0][:9] for n in names)+" | iface")
    for b in sorted(D):
        c=[("%3.0f%%"%(100*np.mean(np.array(D[b][nm])<4.0))) if D[b][nm] else " -" for nm in names]
        print("  %2d-%-3d| "%(b*10,b*10+10)+" | ".join(c)+" | %.0f"%np.mean(D[b]['IF']))
CB="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds"; O="/home/rad/Desktop/claude_out"
nb=lambda k:sorted(glob.glob(CB+"/"+k+"_S2_142_*"),key=os.path.getmtime)[-1]+"/prep"
for k in ("NIL","ENT","LAR"): analyze(k, O+"/fda_%s_S2_142/holo/full_protein_B_vs_AC/reference.pdb"%k, nb(k)+"/protfull.xtc")
analyze("APO", O+"/fda_NIL_S2_142/apo/full_protein_B_vs_AC/reference.pdb", "/tmp/apo_protfull.xtc")
