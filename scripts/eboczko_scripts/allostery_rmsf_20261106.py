import os,sys,glob,warnings,numpy as np
warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
from MDAnalysis.analysis.align import rotation_matrix
O="/home/rad/Desktop/claude_out"
OUT=O+"/lig_contacts_allostery_20261106"; os.makedirs(OUT,exist_ok=True)
SUF=os.environ.get('FDA_SUFFIX','')
AL=os.environ.get('ALIGN','all')          # '' = 20-50ns base; '_ext200' = 100-200ns
STR=1; DISTAL=12.0
LESION=('B',361)
BRIDGES=[('C',268),('B',537),('C',288),('B',546),('C',292),('B',541)]
def sol(k,st,f): return O+"/fda_%s_S2_142%s/%s/solute/%s"%(k,SUF,st,f)
def fpref(k,st):
    p=O+"/fda_%s_S2_142%s/%s/full_protein_B_vs_AC/reference.pdb"%(k,SUF,st)
    return p if os.path.exists(p) else sol(k,st,'reference.pdb')
def ords(chain,resid):
    keys=[];starts=[];last=None
    for i,(c,r) in enumerate(zip(chain,resid)):
        if (c,r)!=last: starts.append(i);keys.append((c,r));last=(c,r)
    return np.array(starts),keys
def rmsf_only(ct,wx,nr):
    ref=mda.Universe(nr);N=ref.atoms.n_atoms
    u=mda.Universe(ct,wx);prot=u.atoms[:N]
    ca=prot.select_atoms("name CA");refca=ref.select_atoms("name CA")
    keys=[(a.chainID,int(a.resid)) for a in refca]
    amask=np.array([a.chainID==AL for a in refca]) if AL in ('A','B','C') else np.ones(len(keys),bool)
    rc=refca.positions-refca.positions[amask].mean(0);fr=[]
    for ts in u.trajectory[::STR]:
        m=ca.positions.copy();m-=m[amask].mean(0);R,_=rotation_matrix(m[amask],rc[amask]);fr.append(m.dot(R.T))
    X=np.array(fr);mean=X.mean(0);return dict(zip(keys,np.sqrt(((X-mean)**2).sum(-1).mean(0))))
def holo(k):
    ct=sol(k,'holo','complex.tpr');wx=sol(k,'holo','whole.xtc');nr=fpref(k,'holo')
    ref=mda.Universe(nr);N=ref.atoms.n_atoms;ra=ref.atoms
    u=mda.Universe(ct,wx);prot=u.atoms[:N]
    ca=prot.select_atoms("name CA");refca=ref.select_atoms("name CA")
    keys=[(a.chainID,int(a.resid)) for a in refca]
    amask=np.array([a.chainID==AL for a in refca]) if AL in ('A','B','C') else np.ones(len(keys),bool)
    refc=refca.positions-refca.positions[amask].mean(0)
    pH=prot.select_atoms("prop mass > 2.0");gi=pH.ix
    chain=[ra[g].chainID for g in gi];resid=[int(ra[g].resid) for g in gi]
    rname={(ra[g].chainID,int(ra[g].resid)):ra[g].resname for g in gi}
    starts,hkeys=ords(chain,resid)
    lig=u.select_atoms("resname %s and prop mass > 2.0"%k)
    fr=[];n=0;ds=np.zeros(len(hkeys))
    for ts in u.trajectory[::STR]:
        n+=1;m=ca.positions.copy();m-=m[amask].mean(0);R,_=rotation_matrix(m[amask],refc[amask]);fr.append(m.dot(R.T))
        if len(lig): ds+=np.minimum.reduceat(distance_array(lig.positions,pH.positions,box=ts.dimensions).min(0),starts)
    X=np.array(fr);mean=X.mean(0);rmsf=dict(zip(keys,np.sqrt(((X-mean)**2).sum(-1).mean(0))))
    return rmsf,dict(zip(hkeys,ds/max(n,1))),rname,n
def run(k,lf):
    try:
        rh,dl,rn,n=holo(k)
        ra_=rmsf_only(sol(k,'apo','complex.tpr'),sol(k,'apo','whole.xtc'),fpref(k,'apo'))
    except Exception as e:
        print("  [%s] ERROR %s"%(k,e),file=lf);import traceback;traceback.print_exc(file=lf);return
    print("\n============ %s allostery%s (holo vs apo, whole.xtc, %d frames) ============"%(k,SUF,n),file=lf)
    rows=[(kk,dl.get(kk,999),rh[kk],ra_[kk],rh[kk]-ra_[kk]) for kk in rh if kk in ra_ and kk in dl]
    dis=[x for x in rows if x[1]>DISTAL];dis.sort(key=lambda x:x[4])
    print("  distal STABILIZED (dRMSF<0), top 12:",file=lf)
    for kk,d,h,a,dd in dis[:12]:
        print("    %s%-5d %-4s dLig=%4.0fA holo=%.2f apo=%.2f dRMSF=%+.2f"%(kk[0],kk[1],rn.get(kk,'?'),d,h,a,dd),file=lf)
    print("  distal DESTABILIZED (dRMSF>0), top 8:",file=lf)
    for kk,d,h,a,dd in sorted(dis,key=lambda x:-x[4])[:8]:
        print("    %s%-5d %-4s dLig=%4.0fA holo=%.2f apo=%.2f dRMSF=%+.2f"%(kk[0],kk[1],rn.get(kk,'?'),d,h,a,dd),file=lf)
    print("  functional sites (dRMSF = holo-apo; negative = rigidified):",file=lf)
    for tag,kk in [("LESION His361B",LESION)]+[("bridge %s%d"%(b[0],b[1]),b) for b in BRIDGES]:
        if kk in rh and kk in ra_:
            print("    %-16s dLig=%4.0fA holo=%.2f apo=%.2f dRMSF=%+.2f"%(tag,dl.get(kk,999),rh[kk],ra_[kk],rh[kk]-ra_[kk]),file=lf)
if __name__=="__main__":
    keys=sys.argv[1:] or ["NIL","ZAV","ENT","LAR","REV"]
    p=OUT+"/allostery%s_align%s.txt"%(SUF or "",AL)
    with open(p,"w") as lf:
        for k in keys: run(k,lf);lf.flush()
    print("DONE ->",p);print(open(p).read())
