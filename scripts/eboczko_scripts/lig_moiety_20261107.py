import os,glob,warnings,numpy as np
warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
CB="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds"
O="/home/rad/Desktop/claude_out"; STR=10; CUT=4.0
nb=lambda k:sorted(glob.glob(CB+"/"+k+"_S2_142_*"),key=os.path.getmtime)[-1]+"/prep"
refp=lambda k:O+"/fda_%s_S2_142/holo/full_protein_B_vs_AC/reference.pdb"%k
ARGS=[('C',268),('C',288),('C',292)]
def ridx(ra,N,ch,rs,names=None):
    idx=[i for i in range(N) if ra[i].chainID==ch and int(ra[i].resid)==rs]
    if names: idx=[i for i in idx if ra[i].name in names]
    return idx
def run(k,lf):
    P=nb(k); ref=mda.Universe(refp(k)); N=ref.atoms.n_atoms; ra=ref.atoms
    u=mda.Universe(P+"/md_50ns.tpr",P+"/md_50ns.xtc"); prot=u.atoms[:N]
    h399=prot[ridx(ra,N,'C',399)]
    guan={a:prot[ridx(ra,N,a[0],a[1],names={'NE','NH1','NH2','CZ'})] for a in ARGS}
    lig=u.select_atoms("resname %s and prop mass > 2.0"%k); names=list(lig.names); el=[n[0] for n in names]
    nfr=0; h=np.zeros(len(lig)); ac={a:np.zeros(len(lig)) for a in ARGS}
    for ts in u.trajectory[::STR]:
        nfr+=1; box=ts.dimensions; lp=lig.positions
        h+=(distance_array(lp,h399.positions,box=box).min(1)<CUT)
        for a in ARGS: ac[a]+=(distance_array(lp,guan[a].positions,box=box).min(1)<CUT)
    h=100*h/nfr
    for a in ARGS: ac[a]=100*ac[a]/nfr
    print("\n================ %s : ligand-atom contacts (%% frames <4A) ================"%k,file=lf)
    print("  -- top ligand atoms on His399 --",file=lf)
    for i in np.argsort(-h)[:12]:
        if h[i]<10: break
        print("    %-6s(%s) His399 %3.0f | Arg268 %3.0f Arg288 %3.0f Arg292 %3.0f"%(names[i],el[i],h[i],ac[('C',268)][i],ac[('C',288)][i],ac[('C',292)][i]),file=lf)
    for a in ARGS:
        print("  -- top ligand atoms on %s%d guanidinium --"%a,file=lf)
        for i in np.argsort(-ac[a])[:8]:
            if ac[a][i]<10: break
            print("    %-6s(%s) Arg%d %3.0f | His399 %3.0f"%(names[i],el[i],a[1],ac[a][i],h[i]),file=lf)
if __name__=="__main__":
    p=O+"/lig_moiety_his399_arg.txt"
    with open(p,"w") as lf:
        for k in ("NIL","ZAV"):
            try: run(k,lf); lf.flush()
            except Exception as e:
                import traceback; print("[%s] ERR %s"%(k,e),file=lf); traceback.print_exc(file=lf)
    print("DONE",p); print(open(p).read())
