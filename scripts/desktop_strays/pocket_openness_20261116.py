#!/usr/bin/env python3
"""Regenerate the §8.7 per-frame pocket-openness array over the FULL 200 ns apo trajectory,
so we can show where the 160 ns docking frame sits in the distribution (ligand plays no role in x-axis).
Rigid NIL pose (nil_pocket.pdb, in the apo reference frame) is used only as a geometric probe of the groove:
  clash_count = # NIL heavy atoms with a protein heavy atom < 2.2 A   (steric openness; lower = more open)
  lined_frac  = fraction of NIL heavy atoms within 4.0 A of protein    (groove present as a lined cleft)
Reproduces §8.7's summary (median ~8 clashes, ~10% clash-free, lined median ~0.87) as a self-check.
Run in the pocket_analysis dir with md_tools python (MDAnalysis):
  cd /home/rad/Desktop/eboczko/pocket_analysis_20261109
  /home/rad/miniconda3/envs/md_tools/bin/python3 pocket_openness_20261116.py
"""
import numpy as np, csv, os
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance

REF   = "apo_ref.pdb"; TRAJ = "apo_fit.xtc"; PROBE = "nil_pocket.pdb"
OUTCSV = "pocket_openness_perframe_20261116.csv"
MARKS  = {"dock_160ns": 160.0, "build_142ns": 142.0}   # frames to flag

u = mda.Universe(REF, TRAJ)
prot = u.select_atoms("protein and not name H*")
pc   = mda.Universe(PROBE).select_atoms("not name H*").positions.copy()   # rigid, reference frame
nprobe = len(pc)
dt_ns = (u.trajectory.dt or 100.0) / 1000.0
print(f"probe heavy atoms={nprobe}  protein heavy atoms={len(prot)}  frames={len(u.trajectory)}  dt={dt_ns} ns")

rows = []
for ts in u.trajectory:
    pairs, dists = capped_distance(pc, prot.positions, max_cutoff=4.0, box=None)
    mind = np.full(nprobe, 99.0)
    if len(pairs):
        np.minimum.at(mind, pairs[:, 0], dists)
    clash = int((mind < 2.2).sum())
    lined = int((mind < 4.0).sum())
    rows.append((ts.frame, round(ts.frame * dt_ns, 3), clash, round(lined / nprobe, 4)))

with open(OUTCSV, "w", newline="") as f:
    w = csv.writer(f); w.writerow(["frame", "time_ns", "clash_count", "lined_frac"]); w.writerows(rows)

clashes = np.array([r[2] for r in rows]); lined = np.array([r[3] for r in rows]); times = np.array([r[1] for r in rows])
n = len(rows)
print(f"\nWROTE {os.path.abspath(OUTCSV)}  ({n} frames)")
print(f"[self-check vs §8.7]  median clashes={int(np.median(clashes))}  "
      f"clash-free(<=0)={(clashes<=0).sum()}/{n}={(clashes<=0).mean()*100:.1f}%  "
      f"<=5 clashes={(clashes<=5).mean()*100:.1f}%  lined median={np.median(lined):.2f}")
print("\n where the flagged frames sit in the openness distribution:")
for name, tns in MARKS.items():
    i = int(round(tns / dt_ns)); i = min(max(i, 0), n - 1)
    c = clashes[i]
    pct_more_open = (clashes < c).mean() * 100          # % of apo frames MORE open (fewer clashes)
    print(f"   {name:12s} frame {i:4d} ({times[i]:.1f} ns): clash={c}  lined={lined[i]:.2f}  "
          f"-> more-open than it: {100-pct_more_open:.0f}% of frames | it's in the top {pct_more_open:.0f}% open")
