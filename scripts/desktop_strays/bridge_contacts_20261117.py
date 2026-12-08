#!/usr/bin/env python3
"""Contact-persistence (occupancy) of the top decomp bridges, per run, holo vs apo, over time.
Geometric complement to the clean split decomp: for each chain-correct bridge, the fraction of frames
the two residues are in contact, on the SAME per-window analysis.xtc the decomp scored.
  occupancy        = % frames with min heavy-atom distance < CUT (4.0 A)
  saltbridge occ.  = % frames with (guanidinium N <-> carboxylate/acceptor O) < SB (3.5 A)  [charged pairs only]
Windows 20-50 / 50-100 / 100-200, each split into 10-ns sub-bins. Runs: NIL ZAV SOR BIL holo + matched apo.
Output: bridge_contacts_20261117.csv  (ligand, state, window, bin_ns, bridge, chain, n_frames, occ, sb_occ)
Run in claude_out with the md_tools python (MDAnalysis):
  /home/rad/miniconda3/envs/md_tools/bin/python3 bridge_contacts_20261117.py
"""
import os, csv, numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

B   = "/home/rad/Desktop/claude_out"
CUT = 4.0     # heavy-atom contact cutoff (A)
SB  = 3.5     # salt-bridge N-O cutoff (A)
TAG = {"20-50":"_S2_142", "50-100":"_S2_142_ext100", "100-200":"_S2_142_ext200"}
WINS= ["20-50","50-100","100-200"]
LIGS= ["NIL","ZAV","SOR","BIL"]
APOD= {"20-50":   f"{B}/fda_NIL_S2_142/apo/full_protein_B_vs_AC",
       "50-100":  f"{B}/fda_ZAV_S2_142_ext100/apo/full_protein_B_vs_AC",
       "100-200": f"{B}/fda_NIL_S2_142_ext200/apo/full_protein_B_vs_AC"}
def hdir(k,w): return f"{B}/fda_{k}{TAG[w]}/holo/full_protein_B_vs_AC"

# bridge = (SMAD3 chain, SMAD3 resid, SMAD4-B resid, salt-bridge-donor-atoms, acceptor-atoms or None)
BR = [
  ("C",268,537,["NH1","NH2","NE"],["OD1","OD2"]),   # Arg268C-Asp537B salt bridge
  ("C",288,546,["NH1","NH2","NE"],["O"]),           # Arg288C-Ala546B (guanidinium <-> backbone O)
  ("C",292,541,["NH1","NH2","NE"],["ND1","NE2"]),   # Arg292C-His541B
  ("C",246,338,["OE1","OE2"],["OG1","N"]),          # Glu246C-Thr338B
  ("C",261,537,None,None),                          # Thr261C-Asp537B (polar, heavy-atom only)
  ("C",260,537,None,None),                          # Phe260C-Asp537B (heavy-atom only)
  ("A",247,337,["OG1","N"],["OE1","OE2"]),          # Thr247A-Glu337B
  ("A",243,337,["NH1","NH2","NE"],["OE1","OE2"]),   # Arg243A-Glu337B
  ("A",246,337,["OE1","OE2"],["OE1","OE2"]),        # Glu246A-Glu337B (acid-acid; heavy-atom tells the story)
]
NAME = {(c,r3,r4):f"{c}{r3}-B{r4}" for c,r3,r4,_,_ in BR}

def sel_res(u, ch, rid):
    # reference.pdb carries author chain + native resid; try chainID then segid
    s = u.select_atoms(f"chainID {ch} and resid {rid} and not name H*")
    if len(s)==0: s = u.select_atoms(f"segid {ch} and resid {rid} and not name H*")
    return s

def occ_for(u, win, w0):
    # returns rows for this universe over this window: per-10ns bin + whole window
    dt = (u.trajectory.dt or 100.0)/1000.0  # ns
    nfr= len(u.trajectory)
    # resolve selections once
    sB = {}  # SMAD4-B residue heavy atoms
    sel3={}; dA={}; aA={}
    ok=True
    for ch,r3,r4,don,acc in BR:
        s3=sel_res(u,ch,r3); b=sel_res(u,"B",r4)
        sel3[(ch,r3,r4)]=s3; sB[(ch,r3,r4)]=b
        if len(s3)==0 or len(b)==0: ok=False
    if not ok:
        print(f"    [warn] empty selection(s) in {win}; chains seen:",sorted(set(u.atoms.chainIDs))[:6]);
    # per-frame min distances
    nbridge=len(BR)
    contact=np.zeros(nbridge); sbhit=np.zeros(nbridge); counted=0
    # also per-10ns bins
    binsize=max(1,int(round(10.0/dt)))
    binc={}; binn={}
    for ts in u.trajectory:
        t=ts.frame*dt
        b10=int(t//10)*10
        counted+=1
        for i,(ch,r3,r4,don,acc) in enumerate(BR):
            s3=sel3[(ch,r3,r4)]; b=sB[(ch,r3,r4)]
            if len(s3)==0 or len(b)==0: continue
            d=distance_array(s3.positions,b.positions)
            if d.min()<CUT:
                contact[i]+=1
                binc[(b10,i)]=binc.get((b10,i),0)+1
            binn[(b10,i)]=binn.get((b10,i),0)+1
            if don and acc:
                da=s3.select_atoms("name "+" ".join(don)); ab=b.select_atoms("name "+" ".join(acc))
                if len(da) and len(ab):
                    if distance_array(da.positions,ab.positions).min()<SB: sbhit[i]+=1
    rows=[]
    for i,(ch,r3,r4,don,acc) in enumerate(BR):
        nm=NAME[(ch,r3,r4)]
        rows.append([win,"ALL",nm,ch,counted,round(100*contact[i]/counted,1) if counted else "",
                     round(100*sbhit[i]/counted,1) if (counted and don and acc) else ""])
        for b10 in sorted({k[0] for k in binn if k[1]==i}):
            n=binn[(b10,i)]; c=binc.get((b10,i),0)
            rows.append([win,f"{b10}-{b10+10}",nm,ch,n,round(100*c/n,1) if n else "",""])
    return rows

def main():
    out=[]
    jobs=[("APO",None)]+[("HOLO",k) for k in LIGS]
    for state,k in jobs:
        for w in WINS:
            d = APOD[w] if state=="APO" else hdir(k,w)
            ref=f"{d}/reference.pdb"; xtc=f"{d}/analysis.xtc"
            lig = "apo" if state=="APO" else k
            if not (os.path.exists(ref) and os.path.exists(xtc)):
                print(f"[skip] {lig} {w}: missing inputs in {d}"); continue
            try:
                u=mda.Universe(ref,xtc)
            except Exception as e:
                print(f"[fail] {lig} {w}: {e}"); continue
            print(f"[run] {lig} {w}: {len(u.atoms)} atoms, {len(u.trajectory)} frames")
            for row in occ_for(u,w,None):
                out.append([lig,state]+row)
    hdr=["ligand","state","window","bin_ns","bridge","chain","n_frames","occ_%","sb_occ_%"]
    with open(f"{B}/bridge_contacts_20261117.csv","w",newline="") as f:
        csv.writer(f).writerows([hdr]+out)
    print("\nWROTE",f"{B}/bridge_contacts_20261117.csv","|",len(out),"rows")
    # quick console: whole-window occupancy of the primary salt bridge
    print("\n Arg268C-Asp537B whole-window occupancy (%):")
    for lig in ["apo"]+LIGS:
        r={w:None for w in WINS}
        for o in out:
            if o[0]==lig and o[4]=="C268-B537" and o[3]=="ALL": r[o[2]]=o[7]
        print(f"   {lig:4s}  "+"  ".join(f"{w}={r[w]}" for w in WINS))

if __name__=="__main__": main()
