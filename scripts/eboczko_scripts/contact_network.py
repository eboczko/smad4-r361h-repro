#!/usr/bin/env python3
"""Interface contact-persistence / allosteric-network analysis for a matched holo vs apo pair.

Tests whether a ligand's apparent MM/GBSA stabilization is a *persistent* interface effect or
apo drift — and specifically whether it reinforces the R361H self-compensation network centered on
Arg268 (the residue CAP strengthened and the groove S2 sits in).

Reads the already-prepared protein-only, PBC-corrected, 20-100 ns / 801-frame trajectories that the
matched-pair scoring produced (each dir holds complex.tpr + analysis.xtc). CPU-only; no GPU, no new MD.

Contacts tracked (author numbering; A,C = SMAD3, B = SMAD4):
  - lesion        His361(B) – Asp408(A)      (should be dead in the mutant)
  - compensation  Asp537(B) – Arg268(C) and Arg268(A)
  - compensation  Ala546(B) – Arg288(C) ;  His541(B) – Arg292(C)
  - global        interface heavy-atom contacts (B vs A+C within 4.5 A)

    python3 contact_network.py --holo <holo .../full_protein_B_vs_AC> --apo <apo ...> \
        --label CAP019_S1 --out <dir>
"""
import argparse, math
from pathlib import Path
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib import distances as D

CONTACTS = [   # (name, chainA, residA, chainB, residB)
    ("lesion His361B-Asp408A", "B", 361, "A", 408),
    ("Asp537B-Arg268C",        "B", 537, "C", 268),
    ("Asp537B-Arg268A",        "B", 537, "A", 268),
    ("Ala546B-Arg288C",        "B", 546, "C", 288),
    ("His541B-Arg292C",        "B", 541, "C", 292),
]
CUT = 4.0        # salt-bridge / close-contact cutoff (A)
IFACE_CUT = 4.5  # interface heavy-atom contact cutoff

def chain_sel(u):
    """Map 'A','B','C' -> a selection string, preferring PDB chainIDs, else segid order."""
    ids = set(getattr(u.atoms, "chainIDs", []))
    if {"A", "B", "C"} <= ids:
        return {c: "chainID %s" % c for c in "ABC"}
    segs = [s for s in u.segments if len(s.atoms) > 0]
    segs = sorted(segs, key=lambda s: s.atoms.indices[0])[:3]
    return {c: "segid %s" % s.segid for c, s in zip("ABC", segs)}

def sidechain(u, sel, resid):
    ag = u.select_atoms("(%s) and resid %d and not backbone and not (name H* or type H)" % (sel, resid))
    if len(ag) == 0:   # Gly or naming edge-case: fall back to all heavy atoms of the residue
        ag = u.select_atoms("(%s) and resid %d and not (name H* or type H)" % (sel, resid))
    return ag

def analyse(d, label):
    d = Path(d)
    top = d/"reference.pdb" if (d/"reference.pdb").exists() else d/"complex.tpr"
    u = mda.Universe(str(top), str(d/"analysis.xtc"))
    sel = chain_sel(u)
    groups = []
    for name, ca, ra, cb, rb in CONTACTS:
        a = sidechain(u, sel[ca], ra); b = sidechain(u, sel[cb], rb)
        groups.append((name, a, b, len(a) > 0 and len(b) > 0))
    B = u.select_atoms("(%s) and not (name H* or type H)" % sel["B"])
    AC = u.select_atoms("((%s) or (%s)) and not (name H* or type H)" % (sel["A"], sel["C"]))
    times, series, iface = [], {n: [] for n, *_ in CONTACTS}, []
    for ts in u.trajectory:
        times.append(ts.time/1000.0)  # ns
        for name, a, b, ok in groups:
            if ok:
                dm = D.distance_array(a.positions, b.positions, box=ts.dimensions).min()
            else:
                dm = np.nan
            series[name].append(dm)
        pairs = D.capped_distance(B.positions, AC.positions, IFACE_CUT, box=ts.dimensions, return_distances=False)
        iface.append(len(pairs))
    t = np.array(times)
    out = {"label": label, "t": t, "iface": np.array(iface, float)}
    for n in series: out[n] = np.array(series[n], float)
    return out

def summ(a):
    return "%.2f A, %3.0f%% <%.1f" % (np.nanmean(a), 100*np.nanmean(a < CUT), CUT)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--holo", required=True); ap.add_argument("--apo", required=True)
    ap.add_argument("--label", default="pair"); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    H = analyse(a.holo, "holo"); A = analyse(a.apo, "apo")

    lines = ["Interface contact-persistence — %s" % a.label,
             "holo frames %d | apo frames %d | window ~%.0f-%.0f ns" % (len(H["t"]), len(A["t"]), H["t"][0], H["t"][-1]),
             "", "%-26s | %-22s | %-22s | holo-apo mean" % ("contact (min sidechain dist)", "HOLO", "APO")]
    rows = [("contact", "holo_mean_A", "holo_pct_lt%.1f" % CUT, "apo_mean_A", "apo_pct_lt%.1f" % CUT, "d_mean_holo_minus_apo")]
    for name, *_ in CONTACTS:
        hm, am = np.nanmean(H[name]), np.nanmean(A[name])
        lines.append("%-26s | %-22s | %-22s | %+.2f A" % (name, summ(H[name]), summ(A[name]), hm-am))
        rows.append((name, "%.3f" % hm, "%.1f" % (100*np.nanmean(H[name] < CUT)),
                     "%.3f" % am, "%.1f" % (100*np.nanmean(A[name] < CUT)), "%.3f" % (hm-am)))
    lines += ["", "interface heavy-atom contacts (B vs A+C, <%.1f A):" % IFACE_CUT,
              "  holo %.0f +/- %.0f   |   apo %.0f +/- %.0f   |   holo-apo %+.0f"
              % (H["iface"].mean(), H["iface"].std(), A["iface"].mean(), A["iface"].std(),
                 H["iface"].mean()-A["iface"].mean())]
    # verdict focused on the Arg268 compensation network
    key = "Asp537B-Arg268C"
    hp = 100*np.nanmean(H[key] < CUT); appct = 100*np.nanmean(A[key] < CUT)
    lines += ["", "ARG268 NETWORK READ:"]
    if hp - appct > 20:
        lines.append("  Asp537-Arg268C is held in holo (%.0f%%) and lost/looser in apo (%.0f%%) -> drug-stabilized"
                     " allosteric contact (supports a real, not apo-drift, effect)." % (hp, appct))
    elif appct - hp > 20:
        lines.append("  Contact is MORE persistent in apo (%.0f%%) than holo (%.0f%%) -> the MM/GBSA gap is likely"
                     " apo behaviour, not drug stabilization." % (appct, hp))
    else:
        lines.append("  Asp537-Arg268C similar in holo (%.0f%%) and apo (%.0f%%) -> no clear drug effect on this"
                     " contact; look to interface-count and other contacts." % (hp, appct))
    (out/"contact_summary.txt").write_text("\n".join(lines)); print("\n".join(lines), flush=True)
    import csv
    with (out/"contact_summary.csv").open("w", newline="") as f:
        w = csv.writer(f); [w.writerow(r) for r in rows]

    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 1, figsize=(8, 6), dpi=150, sharex=True)
        for lab, S, c in [("holo", H, "#2563eb"), ("apo", A, "#ea580c")]:
            ax[0].plot(S["t"], S[key], color=c, lw=1, label=lab)
        ax[0].axhline(CUT, color="#999", ls="--", lw=0.8)
        ax[0].set_ylabel("Asp537(B)–Arg268(C)\nmin dist (Å)"); ax[0].legend(frameon=False); ax[0].set_ylim(0, 15)
        ax[0].set_title("%s — Arg268 compensation contact & interface size (holo vs apo)" % a.label, fontsize=11)
        for lab, S, c in [("holo", H, "#2563eb"), ("apo", A, "#ea580c")]:
            ax[1].plot(S["t"], S["iface"], color=c, lw=1, label=lab)
        ax[1].set_ylabel("interface heavy-atom\ncontacts (B vs A+C)"); ax[1].set_xlabel("time (ns)"); ax[1].legend(frameon=False)
        plt.tight_layout(); plt.savefig(out/"contact_network.png", facecolor="white"); print("plot:", out/"contact_network.png", flush=True)
    except Exception as e:
        print("plot skipped:", e, flush=True)

if __name__ == "__main__":
    main()
