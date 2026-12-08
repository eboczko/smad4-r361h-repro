import os, csv
B="/home/rad/Desktop/claude_out"
def dat(k,tag,ho): return f"{B}/fda_{k}{tag}/{ho}/full_protein_B_vs_AC/DECOMP_PAIRS.dat"
APO={"2050":dat("NIL","_S2_142","apo"),
     "50100":dat("ZAV","_S2_142_ext100","apo"),
     "100200":dat("NIL","_S2_142_ext200","apo")}
TAG={"2050":"_S2_142","50100":"_S2_142_ext100","100200":"_S2_142_ext200"}
def inter(a,c): return ('L::' in a)!=('L::' in c)
def load(path):
    d={}; started=False
    if not (os.path.exists(path) and os.path.getsize(path)>0): return None
    with open(path) as f:
        for line in f:
            if not started:
                if line.startswith('DELTAS'): started=True
                continue
            if not line or line[0] in '|# \t': continue
            p=line.rstrip('\n').split(',')
            if len(p)<18: continue
            a,c=p[0],p[1]
            if not inter(a,c): continue
            try: tot=float(p[17]); el=float(p[8]); vd=float(p[5])
            except: continue
            key=tuple(sorted([a,c]))
            if key not in d or abs(tot)>abs(d[key][0]): d[key]=(tot,el,vd)
    return d
def lm(lbl,rn,i): return f'{rn}:{i}' in lbl
BR=[('ARG','268','ASP','537'),('ARG','288','ALA','546'),('ARG','292','HIS','541'),
    ('ARG','243','GLU','337'),('GLU','246','THR','338'),
    ('THR','261','ASP','537'),('PHE','260','ASP','537')]
def findbr(d,b):
    rn1,i1,rn2,i2=b; best=None
    for (a,c),v in d.items():
        if (lm(a,rn1,i1) and lm(c,rn2,i2)) or (lm(a,rn2,i2) and lm(c,rn1,i1)):
            if best is None or abs(v[0])>abs(best[0]): best=v
    return best
rows=[]
for k in ["NIL","ZAV","SOR","BIL"]:
    apos={w:load(APO[w]) for w in APO}
    for w in ["2050","50100","100200"]:
        h=load(dat(k,TAG[w],"holo")); a=apos[w]
        if h is None: print(f"[pending] {k} {w}"); continue
        if a is None: print(f"[apo missing] {k} {w}"); continue
        print(f"\n=== {k}  {w} ns ===")
        print(f"{'bridge':22s} {'holo':>8s} {'apo':>8s} {'d(h-a)':>9s} {'Elec':>8s} {'vdW':>7s}")
        for b in BR:
            hv=findbr(h,b); av=findbr(a,b)
            if hv is None: continue
            name=f"{b[0]}{b[1]}-{b[2]}{b[3]}"
            av0=av[0] if av else 0.0
            print(f"{name:22s} {hv[0]:8.1f} {av0:8.1f} {hv[0]-av0:9.1f} {hv[1]:8.1f} {hv[2]:7.1f}")
            rows.append([k,w,name,round(hv[0],2),round(av0,2),round(hv[0]-av0,2),round(hv[1],2),round(hv[2],2)])
        allk=set(h)|set(a)
        sh=sorted(((kk, h.get(kk,(0,0,0))[0]-a.get(kk,(0,0,0))[0]) for kk in allk), key=lambda x:-abs(x[1]))[:8]
        print("  top shifts:", ", ".join(f"{'/'.join(x.split('::')[-1] for x in kk)}:{v:+.1f}" for kk,v in sh))
with open(f"{B}/decomp_table_20261109.csv","w",newline="") as f:
    csv.writer(f).writerows([["ligand","window","bridge","holo_tot","apo_tot","delta","holo_elec","holo_vdw"]]+rows)
print(f"\nwrote {B}/decomp_table_20261109.csv  ({len(rows)} rows)")
