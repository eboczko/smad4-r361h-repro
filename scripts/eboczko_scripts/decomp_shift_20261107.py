import os
def load(path):
    if not os.path.exists(path): return None
    d={}
    for line in open(path):
        f=line.rstrip('\n').split(',')
        if len(f)<18 or '::' not in f[0] or '::' not in f[1]: continue
        try: t=float(f[17])
        except: continue
        k=tuple(sorted((f[0],f[1])))
        if k not in d or abs(t)>abs(d[k]): d[k]=t   # keep dominant (real) pair, not last duplicate
    return d
def rank(hp,ap,lab):
    h=load(hp); a=load(ap)
    if not h or not a: print(lab,"missing"); return
    common=[k for k in (set(h)&set(a)) if ('L::' in k[0])!=('L::' in k[1])]
    rows=sorted(((k,h[k]-a[k],h[k],a[k]) for k in common), key=lambda x:x[1])
    print("\n######## %s : interface pairs most STRENGTHENED by ligand ########"%lab)
    print("  %-15s %-15s %9s %9s %9s"%("SMAD3(L)","SMAD4(R)","holo-apo","holo","apo"))
    for k,dd,hh,aa in rows[:15]:
        p=sorted(k,key=lambda s:'R::' in s); print("  %-15s %-15s %9.1f %9.1f %9.1f"%(p[0],p[1],dd,hh,aa))
    print("  ---- most WEAKENED ----")
    for k,dd,hh,aa in sorted(rows,key=lambda x:-x[1])[:6]:
        p=sorted(k,key=lambda s:'R::' in s); print("  %-15s %-15s %9.1f %9.1f %9.1f"%(p[0],p[1],dd,hh,aa))
B="/home/rad/Desktop/claude_out"
rank(B+'/fda_NIL_S2_142/holo/full_protein_B_vs_AC/DECOMP_PAIRS.dat',B+'/fda_NIL_S2_142/apo/full_protein_B_vs_AC/DECOMP_PAIRS.dat','NIL 20-50')
rank(B+'/fda_NIL_S2_142_ext100/holo/full_protein_B_vs_AC/DECOMP_PAIRS.dat',B+'/fda_NIL_S2_142_ext100/apo/full_protein_B_vs_AC/DECOMP_PAIRS.dat','NIL 50-100')
