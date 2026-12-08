import MDAnalysis as mda, numpy as np, re, os, warnings, collections
from MDAnalysis.lib.distances import distance_array, capped_distance
warnings.filterwarnings('ignore')
CB="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds"
APO="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/apo/prep"
CONTACTS=[("His361B-Asp408A","B",361,"A",408),
          ("Asp537B-Arg268C","B",537,"C",268),
          ("Ala546B-Arg288C","B",546,"C",288),
          ("His541B-Arg292C","B",541,"C",292)]
def itp_n(itp):
    n=0;sec=None
    for l in open(itp):
        m=re.match(r'\s*\[\s*(\S+)',l)
        if m:sec=m.group(1).lower();continue
        s=l.split(';')[0]
        if sec=='atoms' and s.strip() and not l.lstrip().startswith(';') and len(s.split())>=6:n+=1
    return n
def ranges(prep):
    sh=prep+"/shared"; nA=itp_n(sh+"/chain_A.itp");nB=itp_n(sh+"/chain_B.itp");nC=itp_n(sh+"/chain_C.itp")
    return {"A":(0,nA),"B":(nA,nA+nB),"C":(nA+nB,nA+nB+nC)}
def analyze(name, prep, tbase):
    tpr=prep+"/"+tbase+".tpr"; xtc=prep+"/"+tbase+".xtc"
    if not(os.path.exists(tpr) and os.path.exists(xtc)): print(name,"-- missing",tbase); return
    u=mda.Universe(tpr,xtc); R=ranges(prep)
    ch=lambda c:u.atoms[R[c][0]:R[c][1]]
    sc=lambda c,r:ch(c).select_atoms("resid %d and not name N CA C O and prop mass > 2.0"%r)
    print("\n===== %s (%s) ====="%(name,tbase))
    pairs=[]
    for nm,ca,ra,cb,rb in CONTACTS:
        ga,gb=sc(ca,ra),sc(cb,rb)
        print("  %-18s %s%d=%s/%dat  %s%d=%s/%dat"%(nm,ca,ra,(ga.resnames[0] if len(ga) else '?'),len(ga),cb,rb,(gb.resnames[0] if len(gb) else '?'),len(gb)))
        pairs.append((nm,ga,gb))
    Bh=ch("B").select_atoms("prop mass > 2.0"); ACh=(ch("A")+ch("C")).select_atoms("prop mass > 2.0")
    t0=None; data=collections.defaultdict(lambda:collections.defaultdict(list))
    for ts in u.trajectory[::10]:
        if t0 is None: t0=ts.time
        b=int((ts.time-t0)//10000)
        for nm,ga,gb in pairs:
            if len(ga) and len(gb):
                data[b][nm].append(distance_array(ga.positions,gb.positions,box=ts.dimensions).min())
        cp=capped_distance(Bh.positions,ACh.positions,4.5,box=ts.dimensions)[0]
        data[b]["IF"].append(len(np.unique(cp[:,0])) if len(cp) else 0)
    hdr="bin(ns) | "+" | ".join("%s"%nm.split('-')[0][-6:] for nm,_,_,_,_ in [(c[0],)+tuple(c[1:]) for c in CONTACTS])+" | iface"
    print("  "+hdr)
    for b in sorted(data):
        cells=[]
        for nm,_,_ in pairs:
            v=np.array(data[b][nm]); cells.append("%3.0f%%"%(100*np.mean(v<4.0)) if len(v) else "  - ")
        print("  %2d-%-2d  | "%(b*10,b*10+10)+" | ".join(cells)+" | %.0f"%np.mean(data[b]["IF"]))
nb=lambda k:sorted(__import__('glob').glob(CB+"/"+k+"_S2_142_*"),key=os.path.getmtime)[-1]+"/prep"
for k in ("NIL","ENT","LAR"): analyze(k, nb(k), "md_50ns")
analyze("APO", APO, "md_100ns")
