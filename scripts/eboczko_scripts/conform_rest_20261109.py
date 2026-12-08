import sys,os,glob,warnings,collections,numpy as np
warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance
CB="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds"
O="/home/rad/Desktop/claude_out"
STR=10; CUT=4.0; OCC=0.5
nb=lambda k:sorted(glob.glob(CB+"/"+k+"_S2_142_*"),key=os.path.getmtime)[-1]+"/prep"
refp=lambda k:O+"/fda_%s_S2_142/holo/full_protein_B_vs_AC/reference.pdb"%k
def run(k,lf):
    P=nb(k); ref=mda.Universe(refp(k)); N=ref.atoms.n_atoms; ra=ref.atoms
    u=mda.Universe(P+"/md_50ns.tpr",P+"/md_50ns.xtc"); prot=u.atoms[:N]; pH=prot.select_atoms("prop mass > 2.0")
    gi=pH.ix; chain=[ra[g].chainID for g in gi]; resid=[int(ra[g].resid) for g in gi]
    rname={(ra[g].chainID,int(ra[g].resid)):ra[g].resname for g in gi}
    keys=[];starts=[];last=None
    for i,(c,r) in enumerate(zip(chain,resid)):
        if (c,r)!=last: starts.append(i);keys.append((c,r));last=(c,r)
    starts=np.array(starts); kidx={kk:i for i,kk in enumerate(keys)}
    lig=u.select_atoms("resname %s and prop mass > 2.0"%k)
    if not len(lig): print("[%s] NO LIGAND"%k,file=lf);return
    t0=None; binc=collections.defaultdict(lambda:np.zeros(len(keys))); nfr=collections.Counter()
    for ts in u.trajectory[::STR]:
        if t0 is None:t0=ts.time
        b=int((ts.time-t0)//10000); nfr[b]+=1
        pr=capped_distance(lig.positions,pH.positions,CUT,box=ts.dimensions)[0]
        if len(pr):
            hit=np.zeros(len(gi)); hit[np.unique(pr[:,1].astype(int))]=1.0
            binc[b]+=np.maximum.reduceat(hit,starts)
    bins=sorted(nfr); sets={}
    print("\n================ %s contact drift, 10 ns bins, 0-200 ns ================"%k,file=lf)
    print(" bin(ns)  nContacts  His399%%  Asn401%%  chains A/B/C",file=lf)
    for b in bins:
        occ=binc[b]/nfr[b]; s=set(keys[i] for i in range(len(keys)) if occ[i]>=OCC); sets[b]=s
        h=100*occ[kidx[('C',399)]] if ('C',399) in kidx else 0
        n=100*occ[kidx[('C',401)]] if ('C',401) in kidx else 0
        a=sum(x[0]=='A' for x in s);bb=sum(x[0]=='B' for x in s);c=sum(x[0]=='C' for x in s)
        print(" %3d-%-3d   %4d       %4.0f    %4.0f     %d/%d/%d"%(b*10,b*10+10,len(s),h,n,a,bb,c),file=lf)
    print("  bin-to-bin Jaccard (1.0 = identical footprint = pose locked):",file=lf)
    for i in range(1,len(bins)):
        x,y=sets[bins[i-1]],sets[bins[i]]; j=len(x&y)/max(len(x|y),1)
        print("   %3d->%3d ns: %.2f"%(bins[i-1]*10,bins[i]*10,j),file=lf)
    core=set.intersection(*[sets[b] for b in bins]) if bins else set()
    print("  PERSISTENT CORE (>=%d%% in every bin): %s"%(int(OCC*100),
        ", ".join("%s%d%s"%(c,r,rname.get((c,r),'')) for c,r in sorted(core)) or "none"),file=lf)
if __name__=="__main__":
    p=O+"/conform_contacts_rest.txt"
    with open(p,"w") as lf:
        for k in ("SOR","BIL","ENT","LAR","REV","IMT"):
            try: run(k,lf);lf.flush()
            except Exception as e:
                import traceback;print("[%s] ERR %s"%(k,e),file=lf);traceback.print_exc(file=lf)
    print("DONE",p);print(open(p).read())
