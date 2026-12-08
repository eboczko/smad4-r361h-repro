#!/usr/bin/env python3
"""CLEAN from-scratch chain-resolved decomp: B-vs-A and B-vs-C for every restorer + apo,
consistent print cutoff (within 8), both per-window (20-50/50-100/100-200) AND a 20-200 aggregate.
Preserves existing data: writes DECOMP_BA_c8.dat / DECOMP_BC_c8.dat (per-frame CSV dropped).
Aggregates go under decomp_clean_20261116/<label>/ (trjcat of the three windows).
Parallel (MAXJ concurrent cells); BA then BC are sequential within a cell (shared gmx temp files).
Launch backgrounded:
  nohup /home/rad/miniconda3/envs/md_tools/bin/python3 decomp_clean_split_20261116.py \
        > /home/rad/Desktop/claude_out/decomp_clean_20261116/launch.log 2>&1 &
"""
import os, subprocess, time, threading, shutil

B     = "/home/rad/Desktop/claude_out"
GMX   = "/usr/local/gromacs2025.4/bin/gmx"
CONDA = "/home/rad/miniconda3/bin/conda"
GENV  = "/home/rad/miniconda3/envs/gmxmpbsa"
MAXJ  = 3                          # box already has a ~16-core mdrun running; leave headroom
DO_AGG = True                      # set False to skip the 20-200 aggregate phase
CLEAN = f"{B}/decomp_clean_20261116"; os.makedirs(CLEAN, exist_ok=True)
LOG   = f"{CLEAN}/run.log"
TAG   = {"20-50":"_S2_142", "50-100":"_S2_142_ext100", "100-200":"_S2_142_ext200"}
def hd(k, tag): return f"{B}/fda_{k}{tag}/holo/full_protein_B_vs_AC"
APOD = {"20-50": f"{B}/fda_NIL_S2_142/apo/full_protein_B_vs_AC",
        "50-100":f"{B}/fda_ZAV_S2_142_ext100/apo/full_protein_B_vs_AC",
        "100-200":f"{B}/fda_NIL_S2_142_ext200/apo/full_protein_B_vs_AC"}
LIGS = ["NIL","ZAV","SOR","BIL"]; WINS = ["20-50","50-100","100-200"]
PARTS = [("BA_c8", ["1","0"]), ("BC_c8", ["1","2"])]    # chA=0, chB=1, chC=2
NEED  = ["complex.tpr","reference.pdb","analysis.xtc","topol.top"]

lock = threading.Lock()
def log(m):
    with lock:
        print(m, flush=True); open(LOG,"a").write(m+"\n")

# ---- within-8 decomp .in, cloned from an existing one so every other setting is identical ----
def make_in8():
    for k in LIGS:
        t = f"{hd(k,'_S2_142')}/mmpbsa_decomp.in"
        if os.path.exists(t):
            txt = open(t).read().replace("within 6","within 8").replace("within  6","within 8")
            p = f"{CLEAN}/mmpbsa_decomp8.in"; open(p,"w").write(txt)
            log(f"[in8] wrote {p} (cloned from {t})")
            return p
    return None
IN8 = make_in8()

def build_ndx(d, ref=None):
    ndx = f"{d}/abc.ndx"
    if os.path.exists(ndx) and os.path.getsize(ndx) > 0: return ndx
    ref = ref or f"{d}/reference.pdb"
    g = {'A':[],'B':[],'C':[]}; idx = 0
    try:
        for L in open(ref):
            if L[:6] in ("ATOM  ","HETATM"):
                idx += 1; ch = L[21]
                if ch in g: g[ch].append(idx)
    except Exception as e:
        log(f"  [ndx fail] {e} {d}"); return None
    if not all(g.values()):
        log(f"  [ndx empty] {d}"); return None
    with open(ndx,"w") as f:
        for name,ch in [("chA","A"),("chB","B"),("chC","C")]:
            f.write(f"[ {name} ]\n")
            for i in range(0,len(g[ch]),15): f.write(" ".join(map(str,g[ch][i:i+15]))+"\n")
    return ndx

def run_decomp(d, ct, tag, cg, label):
    out = f"{d}/DECOMP_{tag}.dat"
    if os.path.exists(out) and os.path.getsize(out) > 0:
        log(f"  [skip] {label} {tag}"); return
    cmd = [CONDA,"run","--no-capture-output","-p",GENV,"gmx_MMPBSA","-O",
           "-i",IN8,"-cs","complex.tpr","-ci","abc.ndx","-cg",cg[0],cg[1],
           "-ct",ct,"-cp","topol.top","-o",f"SUMMARY_{tag}.dat","-do",out,"-nogui"]
    t0 = time.time()
    with open(f"{d}/clean_{tag}.log","w") as f:
        rc = subprocess.run(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT).returncode
    ok = os.path.exists(out) and os.path.getsize(out) > 0
    log(f"  [{tag}] rc={rc} ok={ok} {int(time.time()-t0)}s  {label}")

# ---- jobs ----
def worker_window(label, d):
    if not all(os.path.exists(f"{d}/{n}") and os.path.getsize(f"{d}/{n}")>0 for n in NEED):
        log(f"[skip] {label}: inputs not staged"); return
    if not build_ndx(d): log(f"[FAIL ndx] {label}"); return
    log(f"[start] {label}")
    for tag,cg in PARTS: run_decomp(d, "analysis.xtc", tag, cg, label)
    log(f"[done]  {label}")

def worker_agg(label, srcdirs, ref_dir):
    out = f"{CLEAN}/{label}"; os.makedirs(out, exist_ok=True)
    try:
        xtcs = [f"{s}/analysis.xtc" for s in srcdirs if os.path.exists(f"{s}/analysis.xtc")]
        if len(xtcs) < 2: log(f"[agg skip] {label}: <2 window xtc"); return
        cat = f"{out}/analysis.xtc"
        if not (os.path.exists(cat) and os.path.getsize(cat) > 0):
            r = subprocess.run([GMX,"trjcat","-f",*xtcs,"-o",cat,"-cat"],
                               stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
            if r.returncode != 0 or not os.path.exists(cat):
                log(f"[agg FAIL trjcat] {label}"); return
        for n in ("complex.tpr","topol.top","reference.pdb"):
            if not os.path.exists(f"{out}/{n}"): shutil.copy(f"{ref_dir}/{n}", f"{out}/{n}")
        if not build_ndx(out): log(f"[agg FAIL ndx] {label}"); return
        log(f"[agg start] {label} (20-200)")
        for tag,cg in PARTS: run_decomp(out, "analysis.xtc", tag, cg, f"{label} 20-200")
        log(f"[agg done]  {label}")
    except Exception as e:
        log(f"[agg ERROR] {label}: {e}")

open(LOG,"w").write(f"# clean split decomp (within 8) started {time.ctime()}\n")
if IN8 is None:
    log("FATAL: could not find a template mmpbsa_decomp.in to clone"); raise SystemExit(1)

jobs = []
# windowed
seen = set()
for w in WINS:
    for k in LIGS: jobs.append(("win", f"{k}_{w}_holo", hd(k,TAG[w])))
    if APOD[w] not in seen: jobs.append(("win", f"apo_{w}", APOD[w])); seen.add(APOD[w])
# 20-200 aggregates (use ext200 dir as the topology reference)
if DO_AGG:
    for k in LIGS:
        jobs.append(("agg", f"{k}_holo_20_200", [hd(k,TAG[w]) for w in WINS], hd(k,TAG["100-200"])))
    jobs.append(("agg", "apo_20_200", [APOD[w] for w in WINS], APOD["100-200"]))

log(f"{len(jobs)} jobs queued (MAXJ={MAXJ}, DO_AGG={DO_AGG})")
sem = threading.Semaphore(MAXJ)
def guarded(job):
    with sem:
        if job[0] == "win": worker_window(job[1], job[2])
        else: worker_agg(job[1], job[2], job[3])
threads = [threading.Thread(target=guarded, args=(j,)) for j in jobs]
for t in threads: t.start()
for t in threads: t.join()
log(f"ALL CLEAN DECOMP DONE {time.ctime()}")
