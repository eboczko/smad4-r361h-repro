#!/usr/bin/env python3
"""Split the interface decomp into B-vs-A and B-vs-C separately (no A/C label merging).
Reuses the already-staged per-window decomp inputs (complex.tpr, reference.pdb,
analysis.xtc, topol.top, mmpbsa_decomp.in) in each full_protein_B_vs_AC dir.
Builds an explicit A/B/C index (continuous numbering A=1-198, B=199-431, C=432-627)
and runs gmx_MMPBSA idecomp=4 twice per dir:  B(receptor) vs A,  B(receptor) vs C.
Drops the per-frame CSV (-deo/-eo) for speed. Writes DECOMP_BA.dat / DECOMP_BC.dat.
Runs multiple dirs concurrently; BA and BC are sequential within a dir (shared temp files).
"""
import os, subprocess, time, threading

B    = "/home/rad/Desktop/claude_out"
GMX  = "/usr/local/gromacs2025.4/bin/gmx"
CONDA= "/home/rad/miniconda3/bin/conda"
GENV = "/home/rad/miniconda3/envs/gmxmpbsa"
MAXJ = 3
LOG  = f"{B}/decomp_split_abc.log"

TAG = {"20-50":"_S2_142", "50-100":"_S2_142_ext100", "100-200":"_S2_142_ext200"}
def dd(k, tag, ho): return f"{B}/fda_{k}{tag}/{ho}/full_protein_B_vs_AC"
APO = {"20-50":  dd("NIL","_S2_142","apo"),
       "50-100": dd("ZAV","_S2_142_ext100","apo"),
       "100-200":dd("NIL","_S2_142_ext200","apo")}

# A=1-198 (SMAD3), B=199-431 (SMAD4-mut), C=432-627 (SMAD3) in the continuous run numbering
NDX_SEL = '"chA" resnr 1 to 198; "chB" resnr 199 to 431; "chC" resnr 432 to 627'
# gmx_MMPBSA -cg indices into abc.ndx: chA=0, chB=1, chC=2.  receptor first, ligand second.
PARTS = [("BA", ["1","0"]),   # B vs A
         ("BC", ["1","2"])]   # B vs C
NEED  = ["complex.tpr","reference.pdb","analysis.xtc","topol.top","mmpbsa_decomp.in"]

lock = threading.Lock()
def log(m):
    with lock:
        print(m, flush=True)
        open(LOG,"a").write(m+"\n")

def build_ndx(d):
    """Build A/B/C index from reference.pdb chain IDs (atom order == complex.tpr/analysis.xtc)."""
    ndx = f"{d}/abc.ndx"
    if os.path.exists(ndx) and os.path.getsize(ndx) > 0: return True
    ref = f"{d}/reference.pdb"
    groups = {'A': [], 'B': [], 'C': []}
    idx = 0
    try:
        for L in open(ref):
            if L[:6] in ("ATOM  ", "HETATM"):
                idx += 1
                ch = L[21]
                if ch in groups: groups[ch].append(idx)
    except Exception as e:
        log(f"  [ndx parse fail] {e}  {d}"); return False
    if not all(groups.values()):
        log(f"  [ndx empty] A={len(groups['A'])} B={len(groups['B'])} C={len(groups['C'])}  {d}"); return False
    with open(ndx, "w") as f:
        for name, ch in [("chA","A"), ("chB","B"), ("chC","C")]:   # order: chA=0, chB=1, chC=2
            f.write(f"[ {name} ]\n")
            ids = groups[ch]
            for i in range(0, len(ids), 15):
                f.write(" ".join(map(str, ids[i:i+15])) + "\n")
    log(f"  [ndx ok] A={len(groups['A'])} B={len(groups['B'])} C={len(groups['C'])}  {os.path.basename(os.path.dirname(os.path.dirname(d)))}")
    return True

def run_part(d, tag, cg):
    out = f"{d}/DECOMP_{tag}.dat"
    if os.path.exists(out) and os.path.getsize(out) > 0:
        log(f"  [skip] {tag} already done: {d}"); return
    # no -cr: for a 2-group split the selected B+A (or B+C) is the complex itself (drug-free),
    # so the full 627-residue reference would mismatch. gmx_MMPBSA builds it from -cs + -cg.
    cmd = [CONDA,"run","--no-capture-output","-p",GENV,"gmx_MMPBSA","-O",
           "-i","mmpbsa_decomp.in","-cs","complex.tpr",
           "-ci","abc.ndx","-cg",cg[0],cg[1],"-ct","analysis.xtc","-cp","topol.top",
           "-o",f"SUMMARY_{tag}.dat","-do",f"DECOMP_{tag}.dat","-nogui"]
    t0 = time.time()
    with open(f"{d}/split_{tag}.log","w") as f:
        rc = subprocess.run(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT).returncode
    ok = os.path.exists(out) and os.path.getsize(out) > 0
    log(f"  [{tag}] rc={rc} ok={ok} {int(time.time()-t0)}s  {d}")

def worker(label, d):
    if not all(os.path.exists(f"{d}/{n}") and os.path.getsize(f"{d}/{n}")>0 for n in NEED):
        log(f"[skip] {label}: inputs not staged ({d})"); return
    log(f"[start] {label}  {d}")
    if not build_ndx(d):
        log(f"[FAIL ndx] {label} {d}"); return
    for tag, cg in PARTS:
        run_part(d, tag, cg)
    log(f"[done] {label}")

# assemble jobs: all 4 restorers x 3 windows (holo) + shared apo per window
jobs = []
seen = set()
for w in ["20-50","50-100","100-200"]:
    for k in ["NIL","ZAV","SOR","BIL"]:
        jobs.append((f"{k}_{w}_holo", dd(k, TAG[w], "holo")))
    a = APO[w]
    if a not in seen: jobs.append((f"apo_{w}", a)); seen.add(a)

open(LOG,"w").write(f"# split decomp B-vs-A / B-vs-C  started {time.ctime()}\n")
log(f"{len(jobs)} dirs queued, MAXJ={MAXJ}")
sem = threading.Semaphore(MAXJ)
def guarded(label, d):
    with sem: worker(label, d)
threads = [threading.Thread(target=guarded, args=(l,d)) for l,d in jobs]
for t in threads: t.start()
for t in threads: t.join()
log(f"ALL SPLIT DECOMP DONE {time.ctime()}")
