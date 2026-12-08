import sys, os, csv, warnings, numpy as np
warnings.filterwarnings('ignore')
try:
    from rdkit import Chem; from rdkit.Chem import AllChem, DataStructs; RK=True
except Exception: RK=False
B="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/06_docking"
RD=B+"/s2_focused_redock_20261102"; POS=RD+"/poses"; CSV=RD+"/redock_results.csv"
REC=B+"/20_literature_benchmarks/site_discovery_v1/inputs/receptor_160ns.pdbqt"
KEYRES={399,268,288,292,263,265,273,274,401,249,234}   # restoring residues (§8.2), resid-only
def parse(path, model1=False):
    rec=[]; smi=None; nm=0
    for l in open(path):
        if l.startswith("REMARK SMILES") and "IDX" not in l and smi is None:
            p=l.split(); smi=p[2] if len(p)>=3 else None
        if l.startswith("MODEL"):
            nm+=1
            if model1 and nm>1: break
        if l.startswith(("ATOM","HETATM")):
            at=l[77:].strip()
            if at in ("HD","H"): continue
            try: x,y,z=float(l[30:38]),float(l[38:46]),float(l[46:54])
            except: continue
            ch=l[21].strip() or "?"; 
            try: rid=int(l[22:26])
            except: rid=0
            rec.append((ch,rid,l[17:20].strip(),x,y,z))
    return rec, smi
R,_=parse(REC); Rxyz=np.array([[a[3],a[4],a[5]] for a in R]); Rkey=[(a[0],a[1],a[2]) for a in R]
def contacts(path):
    L,smi=parse(path, model1=True)
    if not L: return set(), smi
    Lxyz=np.array([[a[3],a[4],a[5]] for a in L])
    d=np.sqrt(((Rxyz[:,None,:]-Lxyz[None,:,:])**2).sum(-1)).min(1)
    return {Rkey[i] for i in np.where(d<4.0)[0]}, smi
# CSV: robust manual parse (skip malformed rows)
rows=[r for r in csv.reader(open(CSV)) if len(r)==6]; hdr=rows[0]
best={}
for v,name,score,n_s2,c399,ingr in rows[1:]:
    if c399.strip().lower()!="true" or ingr.strip().lower()!="true": continue
    s=float(score)
    if name not in best or s<best[name][1]: best[name]=(v,s,int(n_s2))
def resids(cs): return {r[1] for r in cs}
fp=lambda smi:(AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(smi),2,2048) if (RK and smi and Chem.MolFromSmiles(smi)) else None)
tani=lambda a,b:(DataStructs.TanimotoSimilarity(a,b) if (a is not None and b is not None) else float('nan'))
def getpose(name): return POS+"/"+best[name][0]+".pdbqt"
NILc,NILs=contacts(getpose("NILOTINIB")); ZAVc,ZAVs=contacts(getpose("ZAVEGEPANT"))
ref=NILc|ZAVc; refR=resids(ref); NILf,ZAVf=fp(NILs),fp(ZAVs)
print("receptor heavy atoms:",len(R)," chains:",sorted({a[0] for a in R}))
print("NIL contacts His399:", 399 in resids(NILc), "| ZAV His399:", 399 in resids(ZAVc))
print("NIL contact resids:",sorted(resids(NILc))); print("ZAV contact resids:",sorted(resids(ZAVc)))
print("\n%-15s %6s %4s %5s %5s %6s %6s  %s"%("name","score","nS2","keyR","Jacc","TanNIL","TanZAV","shared_key_resids"))
done={'nilotinib','zavegepant','entrectinib','larotrectinib','revefenacin','avapritinib','tepotinib','ponatinib','irinotecan','acalabrutinib'}
res=[]
for name,(v,s,n2) in best.items():
    if name.lower() in done: continue
    try: cs,smi=contacts(getpose(name))
    except Exception as e: continue
    rr=resids(cs); jac=len(cs&ref)/len(cs|ref) if (cs|ref) else 0
    keyhit=sorted(rr & KEYRES & refR); f=fp(smi)
    res.append((len(keyhit), jac, name, s, n2, tani(f,NILf), tani(f,ZAVf), keyhit))
res.sort(key=lambda x:(-x[0],-x[1]))
for keyn,jac,name,s,n2,tn,tz,keyhit in res[:25]:
    print("%-15s %6.2f %4d %5d %5.2f %6.2f %6.2f  %s"%(name,s,n2,keyn,jac,tn,tz,keyhit))
