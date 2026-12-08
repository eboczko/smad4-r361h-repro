#!/usr/bin/env python3
"""Corrected chain-resolved decomp sheet, each chain from its OWN decomposition:
  C-bridges  <- B-vs-C split (DECOMP_BC.dat)
  A-bridges  <- B-vs-A split (DECOMP_BA.dat)   [the Glu337 patch: Thr247A/Arg243A/Glu246A]
Each row carries its real Elec/vdW and a Source label. Where a window's split is not finished,
C-rows fall back to the merged B-vs-AC file (valid for C, the dominant partner) marked 'B-vs-AC*',
and A-rows show 'pending' instead of a wrong number. Auto-upgrades if the 100-200 split has landed.
Output: /home/rad/Desktop/claude_out/Decomp_Bridges_CORRECTED.xlsx  (sheet 'Decomp_Corrected').
Run: /home/rad/miniconda3/envs/md_tools/bin/python3 decomp_corrected_sheet_v2_20261116.py
"""
import os
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side

B   = "/home/rad/Desktop/claude_out"
OUT = f"{B}/Decomp_Bridges_CORRECTED.xlsx"
def ddir(k, tag, ho): return f"{B}/fda_{k}{tag}/{ho}/full_protein_B_vs_AC"
TAG = {"20-50":"_S2_142", "50-100":"_S2_142_ext100", "100-200":"_S2_142_ext200"}
APOD = {"20-50": ddir("NIL","_S2_142","apo"),
        "50-100":ddir("ZAV","_S2_142_ext100","apo"),
        "100-200":ddir("NIL","_S2_142_ext200","apo")}
LIGS = ["NIL","ZAV","SOR","BIL"]; WINS = ["20-50","50-100","100-200"]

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
    path = f"{d}/{ {'BA':'DECOMP_BA.dat','BC':'DECOMP_BC.dat','PAIRS':'DECOMP_PAIRS.dat'}[kind] }"
    if path not in CACHE: CACHE[path] = load(path)
    return CACHE[path]
def lm(lbl, rn, i): return f"{rn}:{i}" in lbl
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
    """Return (holo_dict, apo_dict, source) using the correct split file, with fallback for C."""
    if ch == "C":
        h = getdat(hd, "BC")
        if h is not None:
            return h, getdat(ad, "BC"), "B-vs-C"
        return getdat(hd, "PAIRS"), getdat(ad, "PAIRS"), "B-vs-AC*"   # fallback (valid for C)
    else:
        return getdat(hd, "BA"), getdat(ad, "BA"), "B-vs-A"

# ---- workbook ----
wb = Workbook(); ws = wb.active; ws.title = "Decomp_Corrected"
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

r = 2
for k in LIGS:
    for b in BR:
        rn1,i1,rn2,i2,ch = b
        name = f"{rn1}{i1}{ch}-{rn2}{i2}B"
        for w in WINS:
            hdat, adat, src = pick(ddir(k, TAG[w], "holo"), APOD[w], ch)
            ws.cell(r,1,k).font=SUB; ws.cell(r,1).border=BORD
            ws.cell(r,2,w).border=BORD
            ws.cell(r,3,name).border=BORD
            ws.cell(r,4,ch).alignment=CEN; ws.cell(r,4).border=BORD
            if hdat is None:   # split for this window not finished (A-rows at 100-200, usually)
                ws.cell(r,5,src+" (pending)").font=PEND; ws.cell(r,5).border=BORD
                c6=ws.cell(r,6,"pending"); c6.font=PEND; c6.alignment=CEN; c6.border=BORD
                for cc in (7,8,9,10): ws.cell(r,cc).border=BORD
                if ch=="A":
                    for cc in range(1,11):
                        if ws.cell(r,cc).fill.fgColor.rgb in (None,"00000000"): ws.cell(r,cc).fill=AFILL
                r += 1; continue
            hv = findbr(hdat, b); av = findbr(adat, b)
            ws.cell(r,5,src).alignment=CEN; ws.cell(r,5).border=BORD
            if hv is None:     # residue not within cutoff this window
                c6=ws.cell(r,6,"n/a"); c6.font=PEND; c6.alignment=CEN; c6.border=BORD
                for cc in (7,8,9,10): ws.cell(r,cc).border=BORD
            else:
                ht = hv[0]; at = av[0] if av else 0.0
                num(r,6,round(ht,2)); num(r,7,round(at,2)); num(r,8,round(ht-at,2))
                num(r,9,round(hv[1],2)); num(r,10,round(hv[2],2))
            if ch == "A":
                for cc in range(1,11): ws.cell(r,cc).fill = AFILL
            r += 1
    r += 1  # blank row between ligands

ws.cell(r+1,1,"Chain-resolved decomp, each chain from its OWN split: C-bridges from B-vs-C, A-bridges (Glu337 patch: Thr247A/Arg243A/Glu246A) from B-vs-A. Source column shows which. 'B-vs-AC*' = merged fallback (C only, valid). 'pending' = that window's split not finished. Amber = A-B bridge. Elec/vdW are per the source decomposition.").font = Font(italic=True, size=9)
for col,wd in zip("ABCDEFGHIJ",[9,11,17,7,14,11,11,11,11,10]): ws.column_dimensions[col].width = wd
wb.save(OUT)
print("WROTE", OUT, "| data rows:", r-1)
# quick provenance summary
from collections import Counter
print("files loaded:", sum(1 for v in CACHE.values() if v is not None), "/", len(CACHE))
