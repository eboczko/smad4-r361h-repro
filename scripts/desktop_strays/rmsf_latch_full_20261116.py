#!/usr/bin/env python3
"""Full-trajectory latch RMSF for every run, B-aligned, all windows.
Drives the existing allostery_rmsf_20261106.py (ALIGN=B) across:
  FDA_SUFFIX ''        -> 20-50 ns   : NIL ZAV SOR BIL LAR ENT REV IMT
  FDA_SUFFIX '_ext100' -> 50-100 ns  : NIL ZAV SOR BIL
  FDA_SUFFIX '_ext200' -> 100-200 ns : NIL ZAV SOR BIL
then parses the three latch residues (SMAD4-B 537/541/546) holo/apo/dRMSF into one CSV.
Light (~1 core, MDAnalysis). Pass --after to wait for the clean decomp run to finish first.
Run: /home/rad/miniconda3/envs/md_tools/bin/python3 rmsf_latch_full_20261116.py [--after]
"""
import os, re, csv, sys, time, subprocess

O      = "/home/rad/Desktop/claude_out"
SCR    = "/home/rad/Desktop/eboczko/scripts/allostery_rmsf_20261106.py"
PY     = "/home/rad/miniconda3/envs/md_tools/bin/python3"
ALLOUT = O + "/lig_contacts_allostery_20261106"
DECOMP_LOG = O + "/decomp_clean_20261116/run.log"
LATCH  = ["537", "541", "546"]                      # SMAD4-B latch residues
WINMAP = {"": "20-50", "_ext100": "50-100", "_ext200": "100-200"}
PASSES = [("",        ["NIL","ZAV","SOR","BIL","LAR","ENT","REV","IMT"]),
          ("_ext100", ["NIL","ZAV","SOR","BIL"]),
          ("_ext200", ["NIL","ZAV","SOR","BIL"])]

def wait_for_decomp():
    if "--after" not in sys.argv: return
    print("[after] waiting for clean decomp to finish...", flush=True)
    while True:
        try:
            if os.path.exists(DECOMP_LOG) and "ALL CLEAN DECOMP DONE" in open(DECOMP_LOG).read():
                print("[after] decomp done -> starting RMSF", flush=True); return
        except Exception: pass
        time.sleep(300)

def run_pass(suf, ligs):
    env = dict(os.environ); env["FDA_SUFFIX"] = suf; env["ALIGN"] = "B"
    print(f"[rmsf] FDA_SUFFIX='{suf}' ({WINMAP[suf]} ns): {' '.join(ligs)}", flush=True)
    subprocess.run(["nice","-n","10",PY,SCR]+ligs, env=env,
                   stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)

def parse_file(path):
    out = {}; cur = None
    if not os.path.exists(path): return out
    for line in open(path):
        m = re.search(r"={6,}\s+(\w+)\s+allostery", line)
        if m: cur = m.group(1); out[cur] = {}; continue
        m = re.search(r"bridge B(\d+)\s+dLig=.*?holo=([-\d.]+)\s+apo=([-\d.]+)\s+dRMSF=([+-][\d.]+)", line)
        if m and cur and m.group(1) in LATCH:
            out[cur][m.group(1)] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))
    return out

def main():
    wait_for_decomp()
    for suf, ligs in PASSES: run_pass(suf, ligs)
    rows = []
    for suf, ligs in PASSES:
        win = WINMAP[suf]
        data = parse_file(f"{ALLOUT}/allostery{suf}_alignB.txt")
        for lig in ligs:
            d = data.get(lig, {})
            row = [lig, win]
            for res in LATCH:
                row += list(d[res]) if res in d else ["", "", ""]
            rows.append(row)
    hdr = ["ligand", "window"] + sum([[f"B{r}_holo", f"B{r}_apo", f"B{r}_dRMSF"] for r in LATCH], [])
    outcsv = f"{O}/rmsf_latch_full_20261116.csv"
    with open(outcsv, "w", newline="") as f:
        csv.writer(f).writerows([hdr] + rows)
    print("WROTE", outcsv, "|", len(rows), "rows", flush=True)
    # quick console view
    print("\n ligand  window   B537 dRMSF  B541 dRMSF  B546 dRMSF")
    for r in rows:
        d537 = r[4] if r[4] != "" else "-"; d541 = r[7] if r[7] != "" else "-"; d546 = r[10] if r[10] != "" else "-"
        print(f" {r[0]:5s}  {r[1]:8s}  {str(d537):>9s}  {str(d541):>10s}  {str(d546):>10s}")

if __name__ == "__main__":
    main()
