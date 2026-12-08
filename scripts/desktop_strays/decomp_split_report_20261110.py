#!/usr/bin/env python3
"""Full report of the split B-vs-A / B-vs-C decomp.
Writes two CSVs and prints a summary:
  1) decomp_split_panel_20261110.csv  -- the 7-panel bridges, A-side vs C-side, holo/apo/ddG
  2) decomp_split_topAB_20261110.csv   -- UNBIASED top A-B pairs per cell (finds A-B bridges
     beyond the C-biased panel), tail-filtered (SMAD3 resid>=418 / SP2 excluded).
Covers every cell that has the needed DECOMP_B[AC].dat files; apo columns/ddG fill when apo splits land.
"""
import os, csv, re
B = "/home/rad/Desktop/claude_out"
TAG = {"20-50":"_S2_142", "50-100":"_S2_142_ext100", "100-200":"_S2_142_ext200"}
def hd(k, tag): return f"{B}/fda_{k}{tag}/holo/full_protein_B_vs_AC"
APOD = {"20-50": f"{B}/fda_NIL_S2_142/apo/full_protein_B_vs_AC",
        "50-100":f"{B}/fda_ZAV_S2_142_ext100/apo/full_protein_B_vs_AC",
        "100-200":f"{B}/fda_NIL_S2_142_ext200/apo/full_protein_B_vs_AC"}
def inter(a, c): return ("L::" in a) != ("L::" in c)
def parse(lbl):
    p = lbl.split(":"); side = "L" if "L::" in lbl else "R"
    return side, p[-2], p[-1]
def is_tail(lbl):
    s, rn, rid = parse(lbl)
    if rn == "SP2": return True
    try: n = int(re.sub(r"\D","",rid))
    except: return False
    return s == "L" and n >= 418
def load(path, drop_tail=False):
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
        if drop_tail and (is_tail(a) or is_tail(c)): continue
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
def pretty(key):
    (sa,na,ia),(sc,nc,ic) = parse(key[0]), parse(key[1])
    if sa == "R": na,ia,nc,ic = nc,ic,na,ia     # SMAD3 (L) first
    return f"{na}{ia}-{nc}{ic}"
def g(x): return 0.0 if x is None else x

panel_rows, ab_rows = [], []
for k in ["NIL","ZAV","SOR","BIL"]:
    for w in ["20-50","50-100","100-200"]:
        d = hd(k, TAG[w])
        ba, bc = load(f"{d}/DECOMP_BA.dat"), load(f"{d}/DECOMP_BC.dat")
        if ba is None or bc is None: continue
        aba, abc = load(f"{APOD[w]}/DECOMP_BA.dat"), load(f"{APOD[w]}/DECOMP_BC.dat")
        for b in BR:
            name = f"{b[0]}{b[1]}-{b[2]}{b[3]}"
            av,cv = findbr(ba,b), findbr(bc,b)
            aav,acv = findbr(aba,b), findbr(abc,b)
            panel_rows.append([k, w, name, round(g(av),2), round(g(cv),2),
                               round(g(aav),2), round(g(acv),2),
                               round(g(av)-g(aav),2), round(g(cv)-g(acv),2)])
        # unbiased A-B scan (tail-filtered); rank by ddG if apo present else holo
        bat = load(f"{d}/DECOMP_BA.dat", drop_tail=True)
        abat = load(f"{APOD[w]}/DECOMP_BA.dat", drop_tail=True)
        if bat:
            scored = []
            for key, hv in bat.items():
                av = hv; apv = (abat or {}).get(key, 0.0)
                scored.append((key, av, apv, av-apv))
            metric = 3 if abat else 1          # rank by ddG if apo, else holo
            scored.sort(key=lambda x: x[metric])
            for key, hv, apv, dd in scored[:8]:
                if hv >= 0: break
                ab_rows.append([k, w, pretty(key), round(hv,2), round(apv,2), round(dd,2)])

with open(f"{B}/decomp_split_panel_20261110.csv","w",newline="") as f:
    csv.writer(f).writerows([["ligand","window","bridge","A_holo","C_holo","A_apo","C_apo","A_ddG","C_ddG"]]+panel_rows)
with open(f"{B}/decomp_split_topAB_20261110.csv","w",newline="") as f:
    csv.writer(f).writerows([["ligand","window","AB_pair","A_holo","A_apo","A_ddG"]]+ab_rows)
print(f"wrote decomp_split_panel_20261110.csv  ({len(panel_rows)} rows)")
print(f"wrote decomp_split_topAB_20261110.csv  ({len(ab_rows)} rows)")
print("\n=== any A-B pair with real restoration (A_ddG < -2) across cells ===")
seen = set()
for r in ab_rows:
    if r[5] < -2 and r[2] not in seen:
        seen.add(r[2])
for pair in seen:
    hits = [f"{r[0]} {r[1]}:{r[5]}" for r in ab_rows if r[2]==pair and r[5]<-2]
    print(f"  {pair:18s} {', '.join(hits)}")
