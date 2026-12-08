#!/usr/bin/env python3
"""Build the SMAD4 S2 restoration tabulation workbook.
Reads (on the box):
  - /home/rad/Desktop/claude_out/decomp_table_20261109.csv   (decomp bridges; refresh first)
  - /home/rad/Desktop/claude_out/chain_contacts_10ns.txt     (chain-pair contacts)
  - /home/rad/Desktop/claude_out/energy_bins_short.log       (ENT/LAR/REV/IMT 0-50 ddG)
  - /home/rad/Desktop/claude_out/energy_bins_sorbil.log      (SOR/BIL 0-50 ddG)
Hardcodes NIL/ZAV/apo per-bin energy, RMSF, ensemble, verdicts (from the project doc).
Writes /home/rad/Desktop/claude_out/SMAD4_S2_tabulation_20261109.xlsx
"""
import csv, re, os
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

B = "/home/rad/Desktop/claude_out"
OUT = f"{B}/SMAD4_S2_tabulation_20261109.xlsx"

# ---------- hardcoded (project doc fda_s2_ligand_prep.md) ----------
NIL_ddg = {20:-27.11,30:-57.84,40:-78.38,50:-79.24,60:-49.74,70:-46.87,80:-58.69,90:-52.13,
           100:-38.6,110:-38.6,120:-69.8,130:-85.1,140:-67.3,150:-44.8,160:-20.8,170:-14.8,180:-35.8,190:-39.2}
ZAV_ddg = {20:-22.42,30:-26.44,40:-55.73,50:-58.08,60:-64.73,70:-66.28,80:-73.14,90:-72.61,
           100:-65.0,110:-35.8,120:-26.3,130:-27.2,140:-34.9,150:-37.2,160:-8.2,170:4.5,180:-39.9,190:-1.8}
APO_abs = {0:-138.52,10:-127.90,20:-118.94,30:-100.84,40:-72.80,50:-77.55,60:-78.72,70:-77.13,80:-71.39,90:-72.22}

AGG = {'NIL':{'20-50':-54.38,'50-100':-57.37,'100-200':-45.47},
       'ZAV':{'20-50':-34.69,'50-100':-67.06,'100-200':-27.18},
       'SOR':{'20-50':-43.82,'50-100':-40.80,'100-200':-20.73},
       'BIL':{'20-50':-25.73,'50-100':-50.06,'100-200':-10.36},
       'LAR':{'20-50':-3.66},'ENT':{'20-50':1.97},'REV':{'20-50':36.49},'IMT':{'20-50':22.75}}

VERDICT = {'NIL':'RESTORE (durable lead)','ZAV':'RESTORE (frays late)','SOR':'RESTORE (fades most)',
           'BIL':'RESTORE (fades)','LAR':'weak / transient','ENT':'NO RESTORE','REV':'NO RESTORE',
           'IMT':'NO RESTORE (loosens)','APO':'reference'}
MECH = {'NIL':'A+C groove clamp on His399/Asn401; one invariant Arg268-Asp537 salt bridge + loop patch',
        'ZAV':'same A+C clamp; thinner bridge net; primary salt bridge collapses 100-200',
        'SOR':'C-protomer groove; latch rigidified; bridges fade late',
        'BIL':'non-kinase groove binder; restores then fades',
        'LAR':'grips groove then slides off His399 ~20ns',
        'ENT':'B+C cleft, never His399; no restore',
        'REV':'pries chain C off (+RMSF); anti-restore',
        'IMT':'misses groove (C240s/B320s cleft); loosens','APO':'unliganded floor (decays ~40ns)'}

RMSF546 = {'NIL':-3.11,'ZAV':-2.95,'SOR':-3.30,'BIL':-3.40,'LAR':-3.25,'ENT':-0.70,'REV':-1.31,'IMT':-0.66}
RMSF541 = {'NIL':-1.11,'SOR':-1.34,'REV':-0.76}

ENSEMBLE = [('NIL',-10.44,-11.72,-8.93,-10.19),('ZAV',-11.25,-11.55,-8.96,-10.10),
            ('SOR',-9.16,-9.83,-7.98,-9.13),('BIL',-8.24,-8.82,-7.07,-8.16)]

RUNS = ['NIL','ZAV','SOR','BIL','LAR','ENT','REV','IMT','APO']
RESTORERS = ['NIL','ZAV','SOR','BIL']
BINS = [(i, i+10) for i in range(0, 200, 10)]

# ---------- parse energy logs (ddG per bin) ----------
def parse_ebins(path, out):
    if not os.path.exists(path): return
    cur = None
    for line in open(path):
        m = re.search(r'===\s+([A-Z]+)_(\d+)_(\d+)\b', line)
        if m:
            cur = (m.group(1), int(m.group(2))); continue
        if cur and line.strip().startswith('ddG'):
            mm = re.findall(r'[+-]?\d+\.?\d+', line)
            if mm: out.setdefault(cur[0], {})[cur[1]] = float(mm[-1])
            cur = None

EB = {}
parse_ebins(f"{B}/energy_bins_short.log", EB)
parse_ebins(f"{B}/energy_bins_sorbil.log", EB)

# ---------- parse ext200_deep per-bin curves (NIL/ZAV 100-200, SOR/BIL 50-200) ----------
def parse_curve(path):
    out = {}
    if not os.path.exists(path): return out
    for L in open(path):
        m = re.match(r'\s*[A-Z]+_(\d+)_(\d+)\s+holo=(\S+)\s+apo=(\S+)', L)
        if m:
            try: holo=float(m.group(3)); apo=float(m.group(4))
            except: continue
            out[int(m.group(1))] = (holo, apo, round(holo-apo, 2))   # compute ddG (handles 'None')
    return out
CURVES = {k: parse_curve(f"{B}/ext200_deep/{k}_curve.txt") for k in ['NIL','ZAV','SOR','BIL']}
APO_full = dict(APO_abs)   # 0-90 known; fill 50-190 from any curve's apo column (shared reference)
for k in ['SOR','BIL','NIL','ZAV']:
    for b,(h,a,d) in CURVES[k].items(): APO_full[b] = a

# ---------- parse chain contacts ----------
def parse_contacts(path):
    data = {}; cur = None
    if not os.path.exists(path): return data
    for line in open(path):
        m = re.search(r'====\s+([A-Z]+)\s*:', line)
        if m: cur = m.group(1); data[cur] = []; continue
        if cur:
            p = line.split()
            if len(p) >= 4 and re.match(r'^\d+-\d+$', p[0]):
                try: data[cur].append((p[0], int(p[1]), int(p[2]), int(p[3])))
                except: pass
    return data
CONTACTS = parse_contacts(f"{B}/chain_contacts_10ns.txt")

# ---------- parse decomp table ----------
DECOMP = []
dpath = f"{B}/decomp_table_20261109.csv"
if os.path.exists(dpath):
    with open(dpath) as f:
        r = csv.reader(f); hdr = next(r, None)
        for row in r:
            if len(row) >= 8: DECOMP.append(row)

# ================= build workbook =================
wb = Workbook()
HDR = Font(bold=True, color="FFFFFF"); HFILL = PatternFill("solid", fgColor="2F5496")
SUBHDR = Font(bold=True); PEND = Font(italic=True, color="999999")
THIN = Side(style="thin", color="D9D9D9"); BORD = Border(THIN,THIN,THIN,THIN)
CEN = Alignment(horizontal="center"); LEFT = Alignment(horizontal="left", vertical="top", wrap_text=True)

def hdr_row(ws, cols, row=1):
    for j,c in enumerate(cols,1):
        cell = ws.cell(row, j, c); cell.font = HDR; cell.fill = HFILL
        cell.alignment = CEN; cell.border = BORD
    ws.freeze_panes = ws.cell(row+1,1)

def num(ws,r,c,v,fmt="0.0"):
    cell = ws.cell(r,c,v)
    if isinstance(v,(int,float)): cell.number_format = fmt; cell.alignment = CEN
    cell.border = BORD
    return cell

# ---- Sheet 1: Summary ----
ws = wb.active; ws.title = "Summary"
ws["A1"] = "SMAD4 R361H — S2 restoration campaign: results tabulation"
ws["A1"].font = Font(bold=True, size=14)
ws["A2"] = "Generated 2026-11-09. protein_B_vs_AC matched MM/GBSA vs cluster_003 S2 apo (frame 142). Ro@S2 benchmark -30.2 (100-200ns)."
ws["A2"].font = Font(italic=True, size=9)
hdr_row(ws, ["Run","Verdict","ddG 20-50","ddG 50-100","ddG 100-200","Mechanism"], row=4)
for i,k in enumerate(RUNS):
    r = 5+i
    ws.cell(r,1,k).font = SUBHDR; ws.cell(r,1).border=BORD
    ws.cell(r,2,VERDICT[k]).border=BORD
    a = AGG.get(k,{})
    for j,w in enumerate(['20-50','50-100','100-200']):
        v = a.get(w)
        if v is not None: num(ws,r,3+j,v)
        else:
            c=ws.cell(r,3+j,"pending" if k in('SOR','BIL') and w!='20-50' else "—"); c.font=PEND; c.border=BORD; c.alignment=CEN
    ws.cell(r,6,MECH[k]).alignment=LEFT; ws.cell(r,6).border=BORD
r = 5+len(RUNS)+1
ws.cell(r,1,"Durability ranking (full trajectory):").font=SUBHDR
ws.cell(r+1,1,"NIL  >>  SOR  >  ZAV  >  BIL  >  LAR   >>   ENT  ~  apo  >  REV , IMT")
ws.cell(r+3,1,"Headline: NIL is the durable lead. ZAV's fade = its primary Arg268-Asp537 salt bridge collapsing (-22 -> -5.6 at 100-200)").font=Font(italic=True)
ws.cell(r+4,1,"while NIL's holds (-20.4). S2 is a cryptic plastic PPI groove (groove ~100%, pocket ~0.5%, pose fits ~10%; induced fit).").font=Font(italic=True)
ws.column_dimensions['A'].width=26; ws.column_dimensions['B'].width=22
for col in 'CDE': ws.column_dimensions[col].width=12
ws.column_dimensions['F'].width=60

# ---- Sheet 2: Total energy per 10ns ----
ws = wb.create_sheet("TotalEnergy_10ns")
cols = ["Run (ddG kcal/mol)"] + [f"{a}-{b}" for a,b in BINS]
hdr_row(ws, cols)
def energy_for(run, a):
    if run=='APO': return APO_full.get(a)            # absolute floor (full 0-200), not ddG
    if run=='NIL': return NIL_ddg.get(a)
    if run=='ZAV': return ZAV_ddg.get(a)
    if run in ('SOR','BIL'):
        if a in CURVES[run]: return CURVES[run][a][2]  # 50-200 per-bin ddG from curve
        return EB.get(run,{}).get(a)                   # 0-50 from matched scoring
    return EB.get(run,{}).get(a)                       # ENT/LAR/REV/IMT 0-50
for i,run in enumerate(RUNS):
    r=2+i; ws.cell(r,1,run+(" (apo abs)" if run=='APO' else "")).font=SUBHDR; ws.cell(r,1).border=BORD
    for j,(a,b) in enumerate(BINS):
        v = energy_for(run,a)
        if v is not None: num(ws,r,2+j,v)
        else:
            c=ws.cell(r,2+j,""); c.border=BORD
            if run in('SOR','BIL') and a>=50: c.value="agg"; c.font=PEND; c.alignment=CEN
ws.cell(len(RUNS)+3,1,"Note: SOR/BIL 50-200 per-bin not run (aggregates in Summary: SOR 100-200 -20.73, BIL 20-50 -25.73). APO row is the absolute floor (shared reference), not a ddG.").font=Font(italic=True,size=9)
ws.cell(len(RUNS)+4,1,"Caveat: in the first 50ns the apo reference is still decaying (-138->-73), so per-bin ddG tilts negative by 40-50ns for every ligand (apo transient, not late restoration). Robust read = 20-50 aggregate.").font=Font(italic=True,size=9)
ws.column_dimensions['A'].width=20

# ---- Sheet 3: Decomp bridges (grouped ligand -> bridge -> window) ----
ws = wb.create_sheet("Decomp_Bridges")
hdr_row(ws, ["Ligand","Window(ns)","Bridge (C=SMAD3 / B=SMAD4)","holo TOTAL","apo TOTAL","delta(h-a)","holo Elec","holo vdW"])
WINLAB={'2050':'20-50','50100':'50-100','100200':'100-200'}
LIGORD={'NIL':0,'ZAV':1,'SOR':2,'BIL':3}
BRORD={'ARG268-ASP537':0,'ARG288-ALA546':1,'ARG292-HIS541':2,'ARG243-GLU337':3,
       'GLU246-THR338':4,'THR261-ASP537':5,'PHE260-ASP537':6}
WINORD={'2050':0,'50100':1,'100200':2}
DEC_SORTED=sorted(DECOMP, key=lambda row:(LIGORD.get(row[0],9), BRORD.get(row[2],9), WINORD.get(row[1],9)))
def chainify(bridge):
    # panel bridges are SMAD3res-SMAD4res; SMAD3 side = C-protomer, SMAD4 = B
    try:
        l,rr = bridge.split('-'); return f"{l}C-{rr}B"
    except Exception: return bridge
r=2; prev_lig=None
for row in DEC_SORTED:
    lig,win,bridge,ht,at,dl,el,vd = row[:8]
    if prev_lig is not None and lig != prev_lig: r+=1   # blank row between ligands
    prev_lig=lig
    ws.cell(r,1,lig).font=SUBHDR; ws.cell(r,1).border=BORD
    ws.cell(r,2,WINLAB.get(win,win)).border=BORD
    ws.cell(r,3,chainify(bridge)).border=BORD
    for j,val in enumerate([ht,at,dl,el,vd]):
        try: num(ws,r,4+j,float(val))
        except: ws.cell(r,4+j,val).border=BORD
    r+=1
if r==2: ws.cell(2,1,"(decomp CSV empty — run decomp_tabulate first)").font=PEND
ws.cell(r+1,1,"Grouped ligand -> bridge -> window so each bridge's 3 windows read consecutively. delta=holo-apo (how much the drug restores that contact). Chains: SMAD3 side = C-protomer (reaches the B latch; decomp merges A/C, structural analysis assigns C), SMAD4 side = B.").font=Font(italic=True,size=9)
ws.cell(r+2,1,"All bridges electrostatic (guanidinium salt bridges / backbone H-bonds); vdW ~0. apo collapses each Elec term geometrically. Any missing window = decomp still pending (fills on rerun).").font=Font(italic=True,size=9)
for col,w in zip('ABCDEFGH',[9,11,20,11,11,11,11,10]): ws.column_dimensions[col].width=w

# ---- Sheet 4: Chain-pair contacts ----
ws = wb.create_sheet("Contacts_ChainPair")
hdr_row(ws, ["Ligand","bin(ns)","A-B","A-C","B-C"])
r=2
for lig in RUNS:
    rows = CONTACTS.get(lig) or CONTACTS.get(lig.upper())
    if not rows: continue
    for (binlab,ab,ac,bc) in rows:
        ws.cell(r,1,lig).border=BORD; ws.cell(r,2,binlab).border=BORD
        num(ws,r,3,ab,"0"); num(ws,r,4,ac,"0"); num(ws,r,5,bc,"0"); r+=1
if r==2: ws.cell(2,1,"(chain_contacts_10ns.txt not found/empty)").font=PEND
ws.cell(r+1,1,"Unique inter-chain residue pairs <4.5A per 10ns. A,C=SMAD3; B=SMAD4(mut). A-C (SMAD3 dimer) is largest & flat; apo defect = localized B-interface loosening, not dissociation.").font=Font(italic=True,size=9)
for col,w in zip('ABCDE',[9,10,8,8,8]): ws.column_dimensions[col].width=w

# ---- Sheet 5: RMSF chain B ----
ws = wb.create_sheet("RMSF_ChainB")
hdr_row(ws, ["Run","B546 dRMSF (B-aligned)","B541 dRMSF","Reads"])
notes={'NIL':'latch rigidified; sustained 100-200','ZAV':'latch rigidified early; lost by 100-200',
       'SOR':'rigidifies latch as hard as NIL (C-side)','BIL':'rigidifies latch','LAR':'NIL-like 20-50 then slides off',
       'ENT':'muted/mixed','REV':'inverts (+ global) — pries chain C off','IMT':'minimal (misses groove)'}
for i,k in enumerate([x for x in RUNS if x!='APO']):
    r=2+i; ws.cell(r,1,k).font=SUBHDR; ws.cell(r,1).border=BORD
    num(ws,r,2,RMSF546[k])
    if k in RMSF541: num(ws,r,3,RMSF541[k])
    else: ws.cell(r,3,"—").alignment=CEN; ws.cell(r,3).border=BORD
    ws.cell(r,4,notes.get(k,"")).alignment=LEFT; ws.cell(r,4).border=BORD
ws.cell(11,1,"Negative = ligand rigidifies the distal B537/541/546 latch loop (floppy in apo, 4.8A) from ~30A away. apo B546 RMSF=4.79. The restoration signature.").font=Font(italic=True,size=9)
for col,w in zip('ABCD',[8,22,14,46]): ws.column_dimensions[col].width=w

# ---- Sheet 6: Ensemble dock ----
ws = wb.create_sheet("Ensemble_Dock")
ws["A1"]="Ensemble docking of the 4 restorers into 21 apo-mutant frames (every 10ns), Vina kcal/mol (lower=better)"
ws["A1"].font=Font(bold=True)
hdr_row(ws, ["Ligand","single-160ns","ens-best","ens-mean (pop-wtd)","ens-median"], row=3)
for i,(k,s,eb,em,md) in enumerate(ENSEMBLE):
    r=4+i; ws.cell(r,1,k).font=SUBHDR; ws.cell(r,1).border=BORD
    num(ws,r,2,s,"0.00"); num(ws,r,3,eb,"0.00"); num(ws,r,4,em,"0.00"); num(ws,r,5,md,"0.00")
ws.cell(9,1,"Every restorer finds a conformation it fits BETTER than the single frame (ens-best<single); median ~ single (frame was typical, not lucky).").font=Font(italic=True,size=9)
ws.cell(10,1,"Validates ensemble docking + induced fit. Caveat: obabel receptor prep (relative read, not absolute); docking != restoration energy.").font=Font(italic=True,size=9)
for col,w in zip('ABCDE',[9,14,11,20,12]): ws.column_dimensions[col].width=w

# ---- Sheet 7: Unbiased top pairs ----
tp_path = f"{B}/decomp_toppairs_20261109.csv"
TP = []
if os.path.exists(tp_path):
    with open(tp_path) as f:
        rr = csv.reader(f); next(rr, None)
        for row in rr:
            if len(row) >= 7: TP.append(row)
ws = wb.create_sheet("TopPairs_Unbiased")
hdr_row(ws, ["Ligand","Window(ns)","Pair","panel/off","delta(h-a)","holo","apo"])
OFFFILL = PatternFill("solid", fgColor="FFF2CC")   # pale amber = off-panel
r = 2; prev = None
for row in TP:
    lig,win,pair,po,dl,ho,ap = row[:7]
    key = (lig,win)
    if prev is not None and key != prev: r += 1   # blank separator between groups
    prev = key
    ws.cell(r,1,lig).border=BORD; ws.cell(r,2,win).border=BORD
    ws.cell(r,3,pair).border=BORD
    pc=ws.cell(r,4,po); pc.border=BORD; pc.alignment=CEN
    for j,val in enumerate([dl,ho,ap]):
        try: num(ws,r,5+j,float(val))
        except: ws.cell(r,5+j,val).border=BORD
    if po=="off":
        for cc in range(1,8): ws.cell(r,cc).fill=OFFFILL
    r += 1
if not TP: ws.cell(2,1,"(run decomp_toppairs_20261109.py first to make the CSV)").font=PEND
ws.cell(r+1,1,"Unbiased: every inter-chain pair ranked by delta=holo-apo per cell (no fixed panel); SMAD3 C-terminal tail (SP2 / resid>=418) filtered. Amber rows = OFF the curated 7-panel.").font=Font(italic=True,size=9)
ws.cell(r+2,1,"Key off-panel: THR247-GLU337 (NIL/SOR/BIL = the Glu337B second prong); ARG288-ALA486 + Arg288 cluster (ZAV off-register, why it frays); SER275-GLU526 (distal, several).").font=Font(italic=True,size=9)
for col,w in zip('ABCDEFG',[9,11,18,10,11,9,8]): ws.column_dimensions[col].width=w

# ---- Sheet 8: Decomp A/C split (panel) ----
sp_path = f"{B}/decomp_split_panel_20261110.csv"
SP = []
if os.path.exists(sp_path):
    with open(sp_path) as f:
        rr = csv.reader(f); next(rr, None)
        for row in rr:
            if len(row) >= 9: SP.append(row)
ws = wb.create_sheet("Decomp_Split_AC")
hdr_row(ws, ["Ligand","Window(ns)","Bridge","A_holo","C_holo","A_apo","C_apo","A_ddG","C_ddG"])
AFILL = PatternFill("solid", fgColor="FFE0B2")   # amber = genuine A-B bridge
r = 2; prev = None
for row in SP:
    lig,win,bridge,ah,ch,aa,ca,addg,cddg = row[:9]
    if prev is not None and lig != prev: r += 1
    prev = lig
    ws.cell(r,1,lig).font=SUBHDR; ws.cell(r,1).border=BORD
    ws.cell(r,2,win).border=BORD; ws.cell(r,3,bridge).border=BORD
    for j,v in enumerate([ah,ch,aa,ca,addg,cddg]):
        try: num(ws,r,4+j,float(v))
        except: ws.cell(r,4+j,v).border=BORD
    try:
        if abs(float(ah)) > 1.0:
            for cc in range(1,10): ws.cell(r,cc).fill=AFILL
    except Exception: pass
    r += 1
if not SP: ws.cell(2,1,"(run decomp_split_report to make decomp_split_panel_20261110.csv)").font=PEND
ws.cell(r+1,1,"B-vs-A and B-vs-C decomposed SEPARATELY (no A/C label merging). A_holo=0 => bridge is pure C-protomer. Amber row = a genuine A-B bridge. Confirms the core six are C; Arg243 is A (was mislabeled C in the merged decomp). 100-200 window pending.").font=Font(italic=True,size=9)
for col,w in zip('ABCDEFGHI',[9,10,16,8,8,8,8,8,8]): ws.column_dimensions[col].width=w

# ---- Sheet 9: A-B patch (unbiased) ----
ab_path = f"{B}/decomp_split_topAB_20261110.csv"
AB = []
if os.path.exists(ab_path):
    with open(ab_path) as f:
        rr = csv.reader(f); next(rr, None)
        for row in rr:
            if len(row) >= 6: AB.append(row)
ws = wb.create_sheet("AB_Patch_Unbiased")
hdr_row(ws, ["Ligand","Window(ns)","A-B pair","A_holo","A_apo","A_ddG"])
HUB = PatternFill("solid", fgColor="C8E6C9")     # green = Glu337B hub
r = 2; prev = None
for row in AB:
    lig,win,pair,ah,aa,addg = row[:6]
    key = (lig,win)
    if prev is not None and key != prev: r += 1
    prev = key
    ws.cell(r,1,lig).border=BORD; ws.cell(r,2,win).border=BORD; ws.cell(r,3,pair).border=BORD
    for j,v in enumerate([ah,aa,addg]):
        try: num(ws,r,4+j,float(v))
        except: ws.cell(r,4+j,v).border=BORD
    if "GLU337" in pair.upper():
        for cc in range(1,7): ws.cell(r,cc).fill=HUB
    r += 1
if not AB: ws.cell(2,1,"(run decomp_split_report to make decomp_split_topAB_20261110.csv)").font=PEND
ws.cell(r+1,1,"Unbiased top A-B pairs (B-vs-A, ranked by ddG, C-tail filtered). Green = the Glu337B hub (Thr247A/Arg243A/Glu246A) = the real A-B restoration patch (~-18 to -21 kcal at 50-100 ns for NIL/SOR/BIL) -- the bidentate second interface. ZAV's A-B patch is weak (why it frays).").font=Font(italic=True,size=9)
for col,w in zip('ABCDEF',[9,10,18,8,8,8]): ws.column_dimensions[col].width=w

wb.save(OUT)
print("WROTE", OUT)
print(f"  decomp rows: {len(DECOMP)} | contacts ligands: {len(CONTACTS)} | ebins ligands: {len(EB)}")
