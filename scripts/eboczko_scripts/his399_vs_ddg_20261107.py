import os,glob,warnings,collections,numpy as np
warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
CB="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds"
O="/home/rad/Desktop/claude_out"; STR=10; HB=3.5
nb=lambda k:sorted(glob.glob(CB+"/"+k+"_S2_142_*"),key=os.path.getmtime)[-1]+"/prep"
refp=lambda k:O+"/fda_%s_S2_142/holo/full_protein_B_vs_AC/reference.pdb"%k
DDG={  # windows 20-30 .. 190-200 (18)
 'NIL':[-27.11,-57.84,-78.38,-79.24,-49.74,-46.87,-58.69,-52.13,-38.63,-38.56,-69.76,-85.10,-67.31,-44.84,-20.75,-14.84,-35.80,-39.17],
 'ZAV':[-22.42,-26.44,-55.73,-58.08,-64.73,-66.28,-73.14,-72.61,-65.01,-35.80,-26.34,-27.21,-34.87,-37.23,-8.17,4.53,-39.92,-1.75]}
def ridx(ra,N,ch,rs,polar=False):
    idx=[i for i in range(N) if ra[i].chainID==ch and int(ra[i].resid)==rs]
    if polar: idx=[i for i in idx if ra[i].name[0] in ('N','O')]
    return idx
def run(k,lf):
    P=nb(k); ref=mda.Universe(refp(k)); N=ref.atoms.n_atoms; ra=ref.atoms
    u=mda.Universe(P+"/md_50ns.tpr",P+"/md_50ns.xtc"); prot=u.atoms[:N]
    h399p=prot[ridx(ra,N,'C',399,True)]; h399a=prot[ridx(ra,N,'C',399)]; n401p=prot[ridx(ra,N,'C',401,True)]
    ca=[]
    for cc,rr in [('C',234),('C',249),('C',399),('C',401),('C',404)]: ca+=ridx(ra,N,cc,rr)
    ca=prot[ca]
    lig=u.select_atoms("resname %s"%k); ligp=lig.select_atoms("name N* or name O*")
    nfr=collections.Counter(); hb=collections.Counter(); c4=collections.Counter(); hb401=collections.Counter(); cC=collections.Counter(); t0=None
    for ts in u.trajectory[::STR]:
        if t0 is None:t0=ts.time
        b=int((ts.time-t0)//10000); nfr[b]+=1; box=ts.dimensions
        if len(ligp) and len(h399p) and distance_array(ligp.positions,h399p.positions,box=box).min()<HB: hb[b]+=1
        if distance_array(lig.positions,h399a.positions,box=box).min()<4.0: c4[b]+=1
        if len(ligp) and len(n401p) and distance_array(ligp.positions,n401p.positions,box=box).min()<HB: hb401[b]+=1
        if distance_array(lig.positions,ca.positions,box=box).min()<4.0: cC[b]+=1
    bins=sorted(nfr)
    print("\n================ %s : His399 H-bond vs ddG (10 ns) ================"%k,file=lf)
    print(" win(ns)  His399_HB%  His399_<4A%  Asn401_HB%  Canchor%   ddG",file=lf)
    occ=[]; dd=[]
    for b in bins:
        w=b*10; g=DDG[k][b-2] if 2<=b<=19 else None
        print(" %3d-%-3d  %6.0f    %7.0f     %7.0f   %6.0f   %s"%(w,w+10,100*hb[b]/nfr[b],100*c4[b]/nfr[b],100*hb401[b]/nfr[b],100*cC[b]/nfr[b],("%.1f"%g) if g is not None else "-"),file=lf)
        if g is not None: occ.append(100*hb[b]/nfr[b]); dd.append(g)
    occ=np.array(occ); dd=np.array(dd)
    if len(occ)>2 and occ.std()>1e-6:
        print("  Pearson r(His399 H-bond%% , ddG) = %+.2f  (negative => more His399 H-bond, stronger restore)"%np.corrcoef(occ,dd)[0,1],file=lf)
    else:
        print("  His399 H-bond%% ~constant (mean %.0f, std %.1f) => anchor always on, nothing to correlate"%(occ.mean(),occ.std()),file=lf)
if __name__=="__main__":
    p=O+"/his399_vs_ddg_0_200.txt"
    with open(p,"w") as lf:
        for k in ("NIL","ZAV"):
            try: run(k,lf); lf.flush()
            except Exception as e:
                import traceback;print("[%s] ERR %s"%(k,e),file=lf);traceback.print_exc(file=lf)
    print("DONE",p); print(open(p).read())
