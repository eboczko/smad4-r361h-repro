#!/usr/bin/env python3
"""Unbiased per-ligand top restoration pairs from pairwise MM/GBSA decomp.
For each ligand x window: rank ALL inter-chain (SMAD3 L:: <-> SMAD4-B R::) residue
pairs by delta = holo_TOTAL - apo_TOTAL (most negative = strongest restoration),
after removing flexible C-terminal tail noise (resname SP2 / SMAD3 resid >= 418).
No fixed panel. Flags pairs that are OFF the curated 7-bridge panel.
Prints a table and writes decomp_toppairs_20261109.csv.
"""
import os, csv, re

B = "/home/rad/Desktop/claude_out"
TOPN = 10
TAIL_MIN = 418   # SMAD3 C-terminal tail start (flexible; excluded)

def dat(k, tag, ho): return f"{B}/fda_{k}{tag}/{ho}/full_protein_B_vs_AC/DECOMP_PAIRS.dat"
TAG = {"20-50": "_S2_142", "50-100": "_S2_142_ext100", "100-200": "_S2_142_ext200"}
APO = {"20-50": dat("NIL", "_S2_142", "apo"),
       "50-100": dat("ZAV", "_S2_142_ext100", "apo"),
       "100-200": dat("NIL", "_S2_142_ext200", "apo")}

# curated fixed panel, as frozensets of residue-id strings (for the on/off flag)
PANEL = {frozenset(x) for x in [("268","537"),("288","546"),("292","541"),
         ("243","337"),("246","338"),("261","537"),("260","537")]}

def parse(lbl):
    # "L::ARG:268" -> (side 'L'/'R', resname 'ARG', resid '268')
    p = lbl.split(":")
    side = "L" if "L::" in lbl else ("R" if "R::" in lbl else "?")
    return side, p[-2], p[-1]

def is_tail(lbl):
    side, rn, rid = parse(lbl)
    if rn == "SP2": return True
    try: ridn = int(re.sub(r"\D", "", rid))
    except: return False
    return side == "L" and ridn >= TAIL_MIN   # only the SMAD3 tail; SMAD4 530s are real

def inter(a, c): return ("L::" in a) != ("L::" in c)

def load(path):
    """key = sorted(label pair) -> TOTAL avg, keeping max-|value| (kills A-copy degeneracy)."""
    d = {}
    if not (os.path.exists(path) and os.path.getsize(path) > 0): return None
    started = False
    for line in open(path):
        if not started:
            if line.startswith("DELTAS"): started = True
            continue
        if not line or line[0] in "|# \t": continue
        p = line.rstrip("\n").split(",")
        if len(p) < 18: continue
        a, c = p[0], p[1]
        if not inter(a, c): continue
        if is_tail(a) or is_tail(c): continue
        try: tot = float(p[17])
        except: continue
        key = tuple(sorted([a, c]))
        if key not in d or abs(tot) > abs(d[key]): d[key] = tot
    return d

def pretty(key):
    # SMAD3 (L) residue first, then SMAD4-B (R)
    (sa, na, ia), (sc, nc, ic) = parse(key[0]), parse(key[1])
    if sa == "R":  # swap so SMAD3 first
        na, ia, nc, ic = nc, ic, na, ia
    return f"{na}{ia}-{nc}{ic}", frozenset([ia, ic])

rows = []
for k in ["NIL", "ZAV", "SOR", "BIL"]:
    for w in ["20-50", "50-100", "100-200"]:
        h = load(dat(k, TAG[w], "holo")); a = load(APO[w])
        if h is None:
            print(f"\n=== {k}  {w} ns === [pending decomp]"); continue
        if a is None:
            print(f"\n=== {k}  {w} ns === [apo missing]"); continue
        delta = {key: h.get(key, 0.0) - a.get(key, 0.0) for key in set(h) | set(a)}
        ranked = sorted(delta.items(), key=lambda kv: kv[1])   # most negative first
        print(f"\n=== {k}  {w} ns  (top {TOPN} restoration pairs, delta = holo-apo) ===")
        shown = 0
        for key, dv in ranked:
            if dv >= 0: break                 # only restoration (negative) pairs
            name, idset = pretty(key)
            tag = "panel " if idset in PANEL else "OFF    "
            print(f"  [{tag}] {name:16s} delta={dv:7.1f}  holo={h.get(key,0):7.1f}  apo={a.get(key,0):6.1f}")
            rows.append([k, w, name, "panel" if idset in PANEL else "off",
                         round(dv, 2), round(h.get(key, 0), 2), round(a.get(key, 0), 2)])
            shown += 1
            if shown >= TOPN: break
        if shown == 0: print("  (no net-restoring inter-chain pairs)")

with open(f"{B}/decomp_toppairs_20261109.csv", "w", newline="") as f:
    csv.writer(f).writerows([["ligand","window","pair","panel_off","delta","holo","apo"]] + rows)
print(f"\nwrote {B}/decomp_toppairs_20261109.csv  ({len(rows)} rows)")
