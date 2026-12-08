#!/usr/bin/env python3
"""Build ONE corrected decomp sheet as a standalone .xlsx to paste into the main workbook.
Reads the merged DECOMP_PAIRS.dat files (which contain every pair, all 3 windows, with Elec/vdW),
extracts the chain-correct bridge set, and labels each with its true chain (from the A/C split):
  6 C-protomer bridges  + the 3-residue A-protomer Glu337 patch (Thr247A, Arg243A, Glu246A).
Output: /home/rad/Desktop/claude_out/Decomp_Bridges_CORRECTED.xlsx  (sheet 'Decomp_Corrected').
Run with the md_tools python (has openpyxl):
  /home/rad/miniconda3/envs/md_tools/bin/python3 decomp_corrected_sheet_20261116.py
"""
import os
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side

B   = "/home/rad/Desktop/claude_out"
OUT = f"{B}/Decomp_Bridges_CORRECTED.xlsx"
def dat(k, tag, ho): return f"{B}/fda_{k}{tag}/{ho}/full_protein_B_vs_AC/DECOMP_PAIRS.dat"
TAG = {"20-50":"_S2_142", "50-100":"_S2_142_ext100", "100-200":"_S2_142_ext200"}
APO = {"20-50": dat("NIL","_S2_142","apo"),
       "50-100":dat("ZAV","_S2_142_ext100","apo"),
       "100-200":dat("NIL","_S2_142_ext200","apo")}
LIGS = ["NIL","ZAV","SOR","BIL"]; WINS = ["20-50","50-100","100-200"]

def inter(a, c): return ("L::" in a) != ("L::" in c)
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
        if key not in d or abs(tot) > abs(d[key][0]): d[key] = (tot, el, vd)   # (TOTAL, Elec, vdW)
    return d
def lm(lbl, rn, i): return f"{rn}:{i}" in lbl
# (resn1,id1, resn2,id2, chain_of_SMAD3_side)  -- SMAD4 side is always B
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

# ---- preload every file once ----
HOLO = {(k,w): load(dat(k, TAG[w], "holo")) for k in LIGS for w in WINS}
APOF = {w: load(APO[w]) for w in WINS}

# ---- workbook ----
wb = Workbook(); ws = wb.active; ws.title = "Decomp_Corrected"
HDR = Font(bold=True, color="FFFFFF"); HFILL = PatternFill("solid", fgColor="2F5496")
SUB = Font(bold=True); AFILL = PatternFill("solid", fgColor="FFE0B2")  # amber = A-protomer bridge
THIN = Side(style="thin", color="D9D9D9"); BORD = Border(THIN,THIN,THIN,THIN); CEN = Alignment(horizontal="center")
cols = ["Ligand","Window(ns)","Bridge","Chain","holo TOTAL","apo TOTAL","delta(h-a)","holo Elec","holo vdW"]
for j,c in enumerate(cols,1):
    cell = ws.cell(1,j,c); cell.font=HDR; cell.fill=HFILL; cell.alignment=CEN; cell.border=BORD
ws.freeze_panes = "A2"
def num(r,c,v,fmt="0.0"):
    cell = ws.cell(r,c,v)
    if isinstance(v,(int,float)): cell.number_format=fmt; cell.alignment=CEN
    cell.border=BORD; return cell

r = 2
for k in LIGS:
    first_lig = True
    for b in BR:
        rn1,i1,rn2,i2,ch = b
        name = f"{rn1}{i1}{ch}-{rn2}{i2}B"
        for w in WINS:
            hv = findbr(HOLO[(k,w)], b); av = findbr(APOF[w], b)
            if hv is None: continue
            ht = hv[0]; at = av[0] if av else 0.0
            ws.cell(r,1,k).font=SUB; ws.cell(r,1).border=BORD
            ws.cell(r,2,w).border=BORD
            ws.cell(r,3,name).border=BORD
            ws.cell(r,4,ch).alignment=CEN; ws.cell(r,4).border=BORD
            num(r,5,round(ht,2)); num(r,6,round(at,2)); num(r,7,round(ht-at,2))
            num(r,8,round(hv[1],2)); num(r,9,round(hv[2],2))
            if ch == "A":
                for cc in range(1,10): ws.cell(r,cc).fill = AFILL
            r += 1
    r += 1  # blank row between ligands

ws.cell(r+1,1,"Corrected decomp: 6 C-protomer bridges + the A-protomer Glu337 patch (Thr247A/Arg243A/Glu246A), all 3 windows, with Elec/vdW. Amber = A-B bridge. Built from the merged DECOMP_PAIRS.dat (every pair, chain assigned from the B-vs-A / B-vs-C split).").font = Font(italic=True, size=9)
for col,wd in zip("ABCDEFGHI",[9,11,17,7,11,11,11,11,10]): ws.column_dimensions[col].width = wd
wb.save(OUT)
print("WROTE", OUT, "| rows:", r-1)
