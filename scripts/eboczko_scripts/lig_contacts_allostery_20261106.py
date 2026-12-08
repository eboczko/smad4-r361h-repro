import sys,os,glob,warnings,collections,numpy as np
warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
from MDAnalysis.analysis.align import rotation_matrix

CB="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/campaign_builds"
O="/home/rad/Desktop/claude_out"
OUT=O+"/lig_contacts_allostery_20261106"; os.makedirs(OUT,exist_ok=True)
STR=10                      # stride (every ~1 ns if 100 ps frames)
DISTAL=12.0                 # A, min-dist-to-ligand threshold for "downstream"
LESION=('B',361)
BRIDGES=[('C',268),('B',537),('C',288),('B',546),('C',292),('B',541)]

nb=lambda k:sorted(glob.glob(CB+"/"+k+"_S2_142_*"),key=os.path.getmtime)[-1]+"/prep"
holo_ref=lambda k:O+"/fda_%s_S2_142/holo/full_protein_B_vs_AC/reference.pdb"%k
def apo_inputs(k):
    d=O+"/fda_%s_S2_142/apo"%k
    r=glob.glob(d+"/**/reference.pdb",recursive=True)
    x=glob.glob(d+"/**/*.xtc",recursive=True)
    return (r[0] if r else None),(x[0] if x else None)

def native(refpdb):
    ref=mda.Universe(refpdb); ra=ref.atoms
    return ref,ra

def res_ordinals(chain,resid):
    """contiguous residue ordinal per atom + reduceat start indices + ordered keys"""
    keys=[];starts=[];last=None;ro=np.empty(len(chain),int)
    for i,(c,r) in enumerate(zip(chain,resid)):
        if (c,r)!=last: starts.append(i); keys.append((c,r)); last=(c,r)
        ro[i]=len(keys)-1
    return ro,np.array(starts),keys

def rmsf_map(top,traj,refpdb):
    ref,ra=native(refpdb); N=ref.atoms.n_atoms
    u=mda.Universe(top,traj); prot=u.atoms[:N]
    ca=prot.select_atoms("name CA"); refca=ref.select_atoms("name CA")
    keys=[(a.chainID,int(a.resid)) for a in refca]
    refc=refca.positions-refca.positions.mean(0)
    frames=[]
    for ts in u.trajectory[::STR]:
        m=ca.positions.copy(); m-=m.mean(0)
        R,_=rotation_matrix(m,refc); frames.append(m.dot(R.T))
    X=np.array(frames); mean=X.mean(0)
    rmsf=np.sqrt(((X-mean)**2).sum(-1).mean(0))
    return dict(zip(keys,rmsf))

def analyze(k,logf):
    P=nb(k); tpr=P+"/md_50ns.tpr"; xtc=P+"/md_50ns.xtc"; rp=holo_ref(k)
    if not os.path.exists(rp): print("  [%s] holo ref MISSING %s"%(k,rp),file=logf); return
    ref,ra=native(rp); N=ref.atoms.n_atoms
    u=mda.Universe(tpr,xtc); prot=u.atoms[:N]; protH=prot.select_atoms("prop mass > 2.0")
    gi=protH.ix
    chain=np.array([ra[g].chainID for g in gi]); resid=np.array([int(ra[g].resid) for g in gi])
    rname={}
    for g in gi: rname[(ra[g].chainID,int(ra[g].resid))]=ra[g].resname
    ro,starts,keys=res_ordinals(chain,resid)
    lig=u.select_atoms("resname %s and prop mass > 2.0"%k)
    if not len(lig): print("  [%s] NO LIGAND"%k,file=logf); return
    nfr=0; occ=np.zeros(len(keys)); dsum=np.zeros(len(keys))
    for ts in u.trajectory[::STR]:
        nfr+=1
        pmin=distance_array(lig.positions,protH.positions,box=ts.dimensions).min(0)
        rmin=np.minimum.reduceat(pmin,starts)
        occ+=(rmin<4.0); dsum+=rmin
    occ=100*occ/nfr; dmean=dsum/nfr
    # ---- full contact footprint ----
    print("\n================ %s : LIGAND CONTACT FOOTPRINT (%d frames) ================"%(k,nfr),file=logf)
    print("  %-9s %-5s %6s %8s"%("residue","resn","occ%","meandA"),file=logf)
    order=np.argsort(-occ)
    for i in order:
        if occ[i]<20: continue
        c,r=keys[i]; print("  %s%-7d %-5s %6.0f %8.1f"%(c,r,rname[(c,r)],occ[i],dmean[i]),file=logf)
    # chain tally of the footprint
    tally=collections.Counter(keys[i][0] for i in range(len(keys)) if occ[i]>=40)
    print("  footprint chains (>=40%% occ):",dict(tally),file=logf)
    # long-range direct contacts (touched <4A but residue centroid far in groove? report any >=40% on a chain)
    # ---- allostery: holo vs apo RMSF ----
    aref,axtc=apo_inputs(k)
    print("\n  --- downstream / allostery (holo-apo Ca RMSF, distal = min-dist>%.0fA) ---"%DISTAL,file=logf)
    if not (aref and axtc and os.path.exists(aref) and os.path.exists(axtc)):
        print("  apo inputs not found under fda_%s_S2_142/apo -> allostery skipped (ref=%s xtc=%s)"%(k,aref,axtc),file=logf)
        rh=rmsf_map(tpr,xtc,rp)
        for tag,kk in [("LESION",LESION)]+[("bridge",b) for b in BRIDGES]:
            if kk in rh: print("  %-7s %s%-5d holoRMSF=%.2f"%(tag,kk[0],kk[1],rh[kk]),file=logf)
        return
    print("  apo: %s"%axtc,file=logf)
    rh=rmsf_map(tpr,xtc,rp); rapo=rmsf_map(aref,axtc,aref)
    dres={keys[i]:dmean[i] for i in range(len(keys))}
    rows=[]
    for kk in rh:
        if kk in rapo and kk in dres:
            rows.append((kk,dres[kk],rh[kk],rapo[kk],rh[kk]-rapo[kk]))
    # top distal responders
    distal=[x for x in rows if x[1]>DISTAL]
    distal.sort(key=lambda x:x[4])   # most stabilized first (negative dRMSF)
    print("  distal STABILIZED (holo rigidifies vs apo), top 12:",file=logf)
    for kk,d,h,a,dd in distal[:12]:
        print("    %s%-5d %-4s  dLig=%4.0fA  holo=%.2f apo=%.2f  dRMSF=%+.2f"%(kk[0],kk[1],rname.get(kk,'?'),d,h,a,dd),file=logf)
    print("  distal DESTABILIZED (holo loosens vs apo), top 8:",file=logf)
    for kk,d,h,a,dd in sorted(distal,key=lambda x:-x[4])[:8]:
        print("    %s%-5d %-4s  dLig=%4.0fA  holo=%.2f apo=%.2f  dRMSF=%+.2f"%(kk[0],kk[1],rname.get(kk,'?'),d,h,a,dd),file=logf)
    # explicit functional sites
    print("  functional-site readout (dRMSF = holo-apo; negative = rigidified):",file=logf)
    for tag,kk in [("LESION His361B",LESION)]+[("bridge %s%d"%(b[0],b[1]),b) for b in BRIDGES]:
        if kk in rh and kk in rapo:
            d=dres.get(kk,float('nan'))
            print("    %-16s dLig=%4.0fA  holo=%.2f apo=%.2f  dRMSF=%+.2f"%(tag,d,rh[kk],rapo[kk],rh[kk]-rapo[kk]),file=logf)

if __name__=="__main__":
    logp=OUT+"/report.txt"
    with open(logp,"w") as logf:
        for k in ("NIL","ZAV","ENT","LAR","REV"):
            try: analyze(k,logf); logf.flush()
            except Exception as e:
                import traceback; print("  [%s] ERROR %s"%(k,e),file=logf); traceback.print_exc(file=logf); logf.flush()
    print("DONE ->",logp)
    print(open(logp).read())
