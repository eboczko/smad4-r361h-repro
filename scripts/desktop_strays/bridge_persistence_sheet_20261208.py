#!/usr/bin/env python3
"""Rebuild Bridge_Persistence_20261117.xlsx from bridge_contacts_20261117.csv.

The original sheet builder was not retained; this reconstructs it from the spec in
decomp_clean_provenance.md s9. Two sheets:
  Bridge_Persistence : whole-window occupancy (bin_ns == ALL)
  Persistence_10ns   : per-10-ns time course, with the ABSOLUTE-TIME FIX --
                       each per-window analysis.xtc restarts its clock at 0, so relative
                       bins are offset by the window start (+20 / +50 / +100 ns) and the
                       trailing edge bin (relative start >= window length) is dropped.
Run: /home/rad/miniconda3/envs/md_tools/bin/python3 bridge_persistence_sheet_20261208.py
"""
import csv, re, os
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side

B   = "/home/rad/Desktop/claude_out"
SRC = f"{B}/bridge_contacts_20261117.csv"
OUT = f"{B}/Bridge_Persistence_20261117.xlsx"
WIN = {"20-50": (20, 30), "50-100": (50, 50), "100-200": (100, 100)}   # start, length
ALIAS = {"pair": "bridge", "group": "chain", "occ": "occ_%", "sb_occ": "sb_occ_%"}

rows = []
with open(SRC) as fh:
    for r in csv.DictReader(fh):
        rows.append({ALIAS.get(k, k): v for k, v in r.items() if k})
if not rows: raise SystemExit(f"no rows in {SRC}")
print("source columns:", sorted(rows[0]))

def absbin(win, b):
    m = re.match(r"^\s*(\d+)\s*-\s*(\d+)\s*$", b or "")
    if not m: return None
    lo, hi = int(m.group(1)), int(m.group(2))
    start, length = WIN[win]
    if lo >= length: return None            # trailing edge bin
    return f"{lo+start}-{min(hi,length)+start}"

HDR  = Font(bold=True, color="FFFFFF"); HFILL = PatternFill("solid", fgColor="2F5496")
THIN = Side(style="thin", color="D9D9D9"); BORD = Border(THIN,THIN,THIN,THIN); CEN = Alignment(horizontal="center")
def sheet(ws, cols, data):
    for j,c in enumerate(cols,1):
        x = ws.cell(1,j,c); x.font=HDR; x.fill=HFILL; x.alignment=CEN; x.border=BORD
    ws.freeze_panes = "A2"
    for i,d in enumerate(data,2):
        for j,c in enumerate(cols,1):
            v = d.get(c,"")
            try: v = float(v) if v not in ("",None) else ""
            except ValueError: pass
            x = ws.cell(i,j,v)
            if isinstance(v,float): x.number_format="0.0"; x.alignment=CEN
            x.border=BORD
    for col,wd in zip("ABCDEFGHI",[9,8,11,11,22,10,10,10,10]): ws.column_dimensions[col].width=wd

whole  = [r for r in rows if (r.get("bin_ns") or "").upper() == "ALL"]
binned = []
for r in rows:
    ab = absbin(r.get("window",""), r.get("bin_ns",""))
    if ab: binned.append({**r, "bin_ns": ab})

wb = Workbook()
sheet(wb.active, ["ligand","state","window","bridge","chain","n_frames","occ_%","sb_occ_%"], whole)
wb.active.title = "Bridge_Persistence"
sheet(wb.create_sheet("Persistence_10ns"),
      ["ligand","state","window","bin_ns","bridge","chain","n_frames","occ_%","sb_occ_%"], binned)
wb.save(OUT)
print(f"WROTE {OUT}  whole-window rows: {len(whole)}  10ns rows: {len(binned)}")
print("absolute bins present:", sorted({r['bin_ns'] for r in binned}, key=lambda s:int(s.split('-')[0])))
