import os
PAIRS=[('ARG','268','ASP','537','b268_537'),('ARG','288','ALA','546','b288_546'),('ARG','292','HIS','541','b292_541')]
def parse(path):
    if not os.path.exists(path): return None
    out={}
    for line in open(path):
        f=line.rstrip('\n').split(',')
        if len(f)<18: continue
        a,b=f[0],f[1]
        for rn1,r1,rn2,r2,lab in PAIRS:
            if (r1 in a and rn1 in a and r2 in b and rn2 in b) or (r2 in a and rn2 in a and r1 in b and rn1 in b):
                try: out[lab]=out.get(lab,0.0)+float(f[17])
                except: pass
    return out
B="/home/rad/Desktop/claude_out"
F=[('NIL holo 20-50',  B+'/fda_NIL_S2_142/holo/full_protein_B_vs_AC/DECOMP_PAIRS.dat'),
   ('NIL apo  20-50',  B+'/fda_NIL_S2_142/apo/full_protein_B_vs_AC/DECOMP_PAIRS.dat'),
   ('NIL holo 50-100', B+'/fda_NIL_S2_142_ext100/holo/full_protein_B_vs_AC/DECOMP_PAIRS.dat'),
   ('NIL apo  50-100', B+'/fda_NIL_S2_142_ext100/apo/full_protein_B_vs_AC/DECOMP_PAIRS.dat'),
   ('NIL holo 100-200',B+'/fda_NIL_S2_142_ext200/holo/full_protein_B_vs_AC/DECOMP_PAIRS.dat'),
   ('NIL apo  100-200',B+'/fda_NIL_S2_142_ext200/apo/full_protein_B_vs_AC/DECOMP_PAIRS.dat')]
print("%-18s %16s %16s %16s"%("window","Arg268-Asp537","Arg288-Ala546","Arg292-His541"))
for lab,p in F:
    r=parse(p)
    if r is None: print("%-18s   (not run yet)"%lab); continue
    print("%-18s %16.2f %16.2f %16.2f"%(lab,r.get('b268_537',0),r.get('b288_546',0),r.get('b292_541',0)))
