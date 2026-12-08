import sys, os, csv, re, warnings, numpy as np
warnings.filterwarnings('ignore')
from rdkit import Chem; from rdkit.Chem import AllChem, DataStructs
from rdkit import RDLogger; RDLogger.DisableLog('rdApp.*')
B="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/06_docking"
RD=B+"/s2_focused_redock_20261102"; POS=RD+"/poses"; CSV=RD+"/redock_results.csv"
REC=B+"/20_literature_benchmarks/site_discovery_v1/inputs/receptor_160ns.pdbqt"
def parse(path, model1=False):
    rec=[]; smi=None; nm=0
    for l in open(path):
        if l.startswith("REMARK SMILES") and "IDX" not in l and smi is None:
            p=l.split(); smi=p[2] if len(p)>=3 else None
        if l.startswith("MODEL"):
            nm+=1
            if model1 and nm>1: break
        if l.startswith(("ATOM","HETATM")):
            if l[77:].strip() in ("HD","H"): continue
            try: x,y,z=float(l[30:38]),float(l[38:46]),float(l[46:54])
            except: continue
            try: rid=int(l[22:26])
            except: rid=0
            rec.append((l[21].strip() or "?",rid,x,y,z))
    return rec, smi
R,_=parse(REC); Rxyz=np.array([[a[2],a[3],a[4]] for a in R]); Rk=[(a[0],a[1]) for a in R]
def contacts(path):
    L,smi=parse(path,True)
    if not L: return set(),smi
    Lxyz=np.array([[a[2],a[3],a[4]] for a in L])
    d=np.sqrt(((Rxyz[:,None,:]-Lxyz[None,:,:])**2).sum(-1)).min(1)
    return {Rk[i] for i in np.where(d<4.0)[0]}, smi
rows=[r for r in csv.reader(open(CSV)) if len(r)==6]
best={}
for v,name,score,n2,c399,ingr in rows[1:]:
    if c399.strip().lower()!="true" or ingr.strip().lower()!="true": continue
    s=float(score)
    if name not in best or s<best[name][1]: best[name]=(v,s,int(n2))
gp=lambda n: POS+"/"+best[n][0]+".pdbqt"
fp=lambda smi:(AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(smi),2,2048) if (smi and Chem.MolFromSmiles(smi)) else None)
tani=lambda a,b:(DataStructs.TanimotoSimilarity(a,b) if (a and b) else 0.0)
def feas(smi):
    if not smi: return '?'
    bad=[]
    if 'C#C' in smi: bad.append('alkyne')
    if re.search(r'\[?P[^a-z]', smi) or smi.rstrip().endswith('P'): bad.append('P')
    for e in ['[Si','[B]','[B','[As','[Se','[Te']:
        if e in smi: bad.append(e.strip('[]'))
    return ','.join(bad) if bad else 'ok'
NILc,NILs=contacts(gp("NILOTINIB")); ZAVc,ZAVs=contacts(gp("ZAVEGEPANT"))
ref=NILc|ZAVc; NILf,ZAVf=fp(NILs),fp(ZAVs)
done={'nilotinib','zavegepant','entrectinib','larotrectinib','revefenacin','avapritinib','tepotinib','ponatinib','irinotecan','acalabrutinib'}
res=[]
for name,(v,s,n2) in best.items():
    if name.lower() in done: continue
    try: cs,smi=contacts(gp(name))
    except: continue
    jac=len(cs&ref)/len(cs|ref) if (cs|ref) else 0; f=fp(smi)
    tn,tz=tani(f,NILf),tani(f,ZAVf); chem=max(tn,tz)
    comb=0.55*jac+0.45*chem
    res.append((comb,jac,tn,tz,s,n2,feas(smi),name))
res.sort(reverse=True)
print("His399 in ref set (frame OK):", any(r[1]==399 for r in ref))
print("\n%-16s %5s %5s %5s %5s %6s %4s  %s"%("name","comb","Jacc","TanN","TanZ","vina","nS2","CGenFF"))
for comb,jac,tn,tz,s,n2,fe,name in res[:20]:
    print("%-16s %5.2f %5.2f %5.2f %5.2f %6.2f %4d  %s"%(name,comb,jac,tn,tz,s,n2,fe))
print("\n--- NIL-analog watchlist (kinase inhibitors), wherever they rank ---")
for name in ["IMATINIB","SORAFENIB","LAPATINIB","TUCATINIB","VEMURAFENIB","RIPRETINIB","BRIGATINIB","TRILACICLIB","CAPMATINIB","REGORAFENIB","NINTEDANIB"]:
    if name in best:
        try: cs,smi=contacts(gp(name))
        except: continue
        jac=len(cs&ref)/len(cs|ref); f=fp(smi)
        print("%-16s Jacc %.2f TanNIL %.2f TanZAV %.2f vina %.2f nS2 %d CGenFF %s"%(name,jac,tani(f,NILf),tani(f,ZAVf),best[name][1],best[name][2],feas(smi)))
