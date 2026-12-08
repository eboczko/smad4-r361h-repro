#!/usr/bin/env python3
"""Parse the split B-vs-A / B-vs-C decomp and show each bridge's A-side vs C-side value.
Answers: does any restoration bridge live on chain A (A-B), or is it all chain C (C-B)?
For each cell with BA+BC done, prints A_holo vs C_holo (and the apo-subtracted deltas
once the matching apo split is also done).
"""
import os
B = "/home/rad/Desktop/claude_out"
TAG = {"20-50":"_S2_142", "50-100":"_S2_142_ext100", "100-200":"_S2_142_ext200"}
def hd(k, tag): return f"{B}/fda_{k}{tag}/holo/full_protein_B_vs_AC"
APOD = {"20-50":  f"{B}/fda_NIL_S2_142/apo/full_protein_B_vs_AC",
        "50-100": f"{B}/fda_ZAV_S2_142_ext100/apo/full_protein_B_vs_AC",
        "100-200":f"{B}/fda_NIL_S2_142_ext200/apo/full_protein_B_vs_AC"}
def inter(a, c): return ("L::" in a) != ("L::" in c)   # B = R::, SMAD3(A or C) = L::
def load(path):
    if not (os.path.exists(path) and os.path.getsize(path) > 0): return None
    d = {}; started = False
    for line in open(path):
        if not started:
            if line.startswith("DELTAS"): started = True
            continue
        if not line or line[0] in "|# \t": continue
        p = line.rstrip("\n").split(",")
        if len(p) < 18: continue
        a, c = p[0], p[1]
        if not inter(a, c): continue
        try: tot = float(p[17])
        except: continue
        key = tuple(sorted([a, c]))
        if key not in d or abs(tot) > abs(d[key]): d[key] = tot
    return d
def lm(lbl, rn, i): return f"{rn}:{i}" in lbl
BR = [("ARG","268","ASP","537"),("ARG","288","ALA","546"),("ARG","292","HIS","541"),
      ("ARG","243","GLU","337"),("GLU","246","THR","338"),("THR","261","ASP","537"),
      ("PHE","260","ASP","537")]
def findbr(d, b):
    if d is None: return None
    rn1,i1,rn2,i2 = b; best = None
    for (a,c), v in d.items():
        if (lm(a,rn1,i1) and lm(c,rn2,i2)) or (lm(a,rn2,i2) and lm(c,rn1,i1)):
            if best is None or abs(v) > abs(best): best = v
    return best
def g(x): return 0.0 if x is None else x
any_done = False
for k in ["NIL","ZAV","SOR","BIL"]:
    for w in ["20-50","50-100","100-200"]:
        d = hd(k, TAG[w])
        ba = load(f"{d}/DECOMP_BA.dat"); bc = load(f"{d}/DECOMP_BC.dat")
        if ba is None or bc is None: continue
        any_done = True
        aba = load(f"{APOD[w]}/DECOMP_BA.dat"); abc = load(f"{APOD[w]}/DECOMP_BC.dat")
        haveapo = aba is not None and abc is not None
        print(f"\n=== {k} {w} ns   (A-side = B-vs-A,  C-side = B-vs-C) ===")
        hdr = f"  {'bridge':16s} {'A_holo':>7s} {'C_holo':>7s}"
        if haveapo: hdr += f" | {'A_apo':>6s} {'C_apo':>6s} {'A_ddG':>6s} {'C_ddG':>6s}"
        print(hdr)
        for b in BR:
            name = f"{b[0]}{b[1]}-{b[2]}{b[3]}"
            av, cv = findbr(ba, b), findbr(bc, b)
            row = f"  {name:16s} {g(av):7.1f} {g(cv):7.1f}"
            if haveapo:
                aav, acv = findbr(aba, b), findbr(abc, b)
                row += f" | {g(aav):6.1f} {g(acv):6.1f} {g(av)-g(aav):6.1f} {g(cv)-g(acv):6.1f}"
            print(row)
if not any_done:
    print("No cell has both DECOMP_BA.dat and DECOMP_BC.dat yet.")
