#!/usr/bin/env python3
"""v3 corrected decomp sheet, built from the CLEAN from-scratch split (within-8) decomp.
Each chain from its OWN split: C-bridges <- DECOMP_BC_c8.dat, A-bridges <- DECOMP_BA_c8.dat.
Three decorrelated windows: 20-50 / 50-100 / 100-200 ns. The 20-200 aggregate is excluded as invalid
(its trjcat output was identical to the 20-50 window, so every aggregate row duplicated 20-50).
No 'pending', no merged fallback.
Output: /home/rad/Desktop/claude_out/Decomp_Bridges_CORRECTED_v3.xlsx  (sheet 'Decomp_Corrected_v3').
Run:  /home/rad/miniconda3/envs/md_tools/bin/python3 decomp_corrected_sheet_v3_20261117.py
"""
import os
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side

B     = "/home/rad/Desktop/claude_out"
CLEAN = f"{B}/decomp_clean_20261116"
OUT   = f"{B}/Decomp_Bridges_CORRECTED_v3clean.xlsx"
TAG   = {"20-50":"_S2_142", "50-100":"_S2_142_ext100", "100-200":"_S2_142_ext200"}
LIGS  = ["NIL","ZAV","SOR","BIL"]
WINS  = ["20-50","50-100","100-200"]   # 20-200 aggregate EXCLUDED as invalid; see footnote
APOD  = {"20-50":   f"{B}/fda_NIL_S2_142/apo/full_protein_B_vs_AC",
         "50-100":  f"{B}/fda_ZAV_S2_142_ext100/apo/full_protein_B_vs_AC",
         "100-200": f"{B}/fda_NIL_S2_142_ext200/apo/full_protein_B_vs_AC"}

def hdir(k, w):
    return f"{CLEAN}/{k}_holo_20_200" if w == "20-200" else f"{B}/fda_{k}{TAG[w]}/holo/full_protein_B_vs_AC"
def adir(w):
    return f"{CLEAN}/apo_20_200" if w == "20-200" else APOD[w]

def inter(a, c): return ("L::" in a) != ("L::" in c)   # B=R::, SMAD3(A or C)=L::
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
        try: tot=float(p[17]); el=float(p[8]); vd=float(p[5])
        except: continue
        key = tuple(sorted([a, c]))
        if key not in d or abs(tot) > abs(d[key][0]): d[key] = (tot, el, vd)
    return d
CACHE = {}
def getdat(d, kind):
    fn = {"BA":"DECOMP_BA_c8.dat", "BC":"DECOMP_BC_c8.dat"}[kind]
    path = f"{d}/{fn}"
    if path not in CACHE: CACHE[path] = load(path)
    return CACHE[path]
def lm(lbl, rn, i): return f"{rn}:{i}" in lbl
# (resn1,id1, resn2,id2, chain_of_SMAD3_side); SMAD4 side is always B
BR = [("ARG","268","ASP","537","C"), ("ARG","288","ALA","546","C"), ("ARG","292","HIS","541","C"),
      ("GLU","246","THR","338","C"), ("THR","261","ASP","537","C"), ("PHE","260","ASP","537","C"),
      ("THR","247","GLU","337","A"), ("ARG","243","GLU","337","A"), ("GLU","246","GLU","337","A")]
def findbr(d, b):
    if d is None: return None
    rn1,i1,rn2,i2,ch = b; best = None
    for (a,c), v in d.items():
        if (lm(a,rn1,i1) and lm(c,rn2,i2)) or (lm(a,rn2,i2) and lm(c,rn1,i1)):
            if best is None or abs(v[0]) > abs(best[0]): best = v
    return best
def pick(hd, ad, ch):
    kind = "BC" if ch == "C" else "BA"
    return getdat(hd, kind), getdat(ad, kind), f"B-vs-{ch}"

# ---- workbook ----
wb = Workbook(); ws = wb.active; ws.title = "Decomp_Corrected_v3"
HDR = Font(bold=True, color="FFFFFF"); HFILL = PatternFill("solid", fgColor="2F5496")
SUB = Font(bold=True); AFILL = PatternFill("solid", fgColor="FFE0B2")   # amber = A-protomer bridge
PEND = Font(italic=True, color="999999")
THIN = Side(style="thin", color="D9D9D9"); BORD = Border(THIN,THIN,THIN,THIN); CEN = Alignment(horizontal="center")
cols = ["Ligand","Window(ns)","Bridge","Chain","Source","holo TOTAL","apo TOTAL","delta(h-a)","holo Elec","holo vdW"]
for j,c in enumerate(cols,1):
    cell = ws.cell(1,j,c); cell.font=HDR; cell.fill=HFILL; cell.alignment=CEN; cell.border=BORD
ws.freeze_panes = "A2"
def num(r,c,v,fmt="0.0"):
    cell = ws.cell(r,c,v)
    if isinstance(v,(int,float)): cell.number_format=fmt; cell.alignment=CEN
    cell.border=BORD; return cell

missing = []
r = 2
for k in LIGS:
    for b in BR:
        rn1,i1,rn2,i2,ch = b
        name = f"{rn1}{i1}{ch}-{rn2}{i2}B"
        for w in WINS:
            hdat, adat, src = pick(hdir(k, w), adir(w), ch)
            ws.cell(r,1,k).font=SUB; ws.cell(r,1).border=BORD
            ws.cell(r,2,w).border=BORD
            ws.cell(r,3,name).border=BORD
            ws.cell(r,4,ch).alignment=CEN; ws.cell(r,4).border=BORD
            ws.cell(r,5,src).alignment=CEN; ws.cell(r,5).border=BORD
            if hdat is None:
                if (k,w,ch) not in missing: missing.append((k,w,ch))
                c6=ws.cell(r,6,"file missing"); c6.font=PEND; c6.alignment=CEN; c6.border=BORD
                for cc in (7,8,9,10): ws.cell(r,cc).border=BORD
            else:
                hv = findbr(hdat, b); av = findbr(adat, b)
                if hv is None:
                    c6=ws.cell(r,6,"n/a"); c6.font=PEND; c6.alignment=CEN; c6.border=BORD
                    for cc in (7,8,9,10): ws.cell(r,cc).border=BORD
                else:
                    ht=hv[0]; at=av[0] if av else 0.0
                    num(r,6,round(ht,2)); num(r,7,round(at,2)); num(r,8,round(ht-at,2))
                    num(r,9,round(hv[1],2)); num(r,10,round(hv[2],2))
            if ch == "A":
                for cc in range(1,11):
                    if ws.cell(r,cc).fill.fgColor.rgb in (None,"00000000"): ws.cell(r,cc).fill = AFILL
            r += 1
    r += 1  # blank row between ligands

ws.cell(r+1,1,"v3 — CLEAN from-scratch split decomp (within 8): C-bridges from DECOMP_BC_c8.dat, A-bridges (Glu337 patch: Thr247A/Arg243A/Glu246A) from DECOMP_BA_c8.dat. Three decorrelated windows (20-50 / 50-100 / 100-200 ns). The 20-200 ns aggregate is EXCLUDED: its trjcat step produced a trajectory identical to the 20-50 ns window, so every aggregate row was a duplicate of 20-50 and invalid. Do not reinstate it without fixing that trjcat. Amber = A-B bridge. Elec/vdW per the source decomposition. Glu246A-Glu337B may show repulsive +Elec (acid-acid desolvation, not a true bridge).").font = Font(italic=True, size=9)
for col,wd in zip("ABCDEFGHIJ",[9,11,17,7,10,11,11,11,11,10]): ws.column_dimensions[col].width = wd
wb.save(OUT)
print("WROTE", OUT, "| data rows:", r-1)
print("files loaded ok:", sum(1 for v in CACHE.values() if v is not None), "/", len(CACHE))
if missing: print("MISSING split files for:", missing)
else: print("all split files found.")
