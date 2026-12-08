#!/usr/bin/env python3
"""Stamp chain IDs onto a gmx-exported Solute PDB (protein A/B/C by chain_*.itp order, ligand = L),
so PyMOL shows unambiguous chains instead of merging same-numbered residues across chains.

    python3 stamp_chains_20261024.py --pdb ~/Desktop/claude_out/cap_s1_100ns.pdb \
        --prep <build/.../prep> --out ~/Desktop/claude_out/cap_s1_100ns_chains.pdb
"""
import argparse
from pathlib import Path

def itp_count(p):
    n=0; sec=''
    for l in Path(p).read_text().splitlines():
        s=l.split(';')[0].strip()
        if s.startswith('['): sec=s.strip('[] ').strip(); continue
        if sec=='atoms' and s and s.split()[0].isdigit(): n+=1
    return n

HIS={'HSD':'HIS','HSE':'HIS','HSP':'HIS'}   # friendlier names for display
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--pdb',required=True); ap.add_argument('--prep',required=True)
    ap.add_argument('--out',required=True); ap.add_argument('--lig-chain',default='L',dest='ligc')
    a=ap.parse_args()
    sh=Path(a.prep)/'shared'
    nA,nB,nC=[itp_count(sh/('chain_%s.itp'%c)) for c in 'ABC']
    nprot=nA+nB+nC
    bounds=[(0,nA,'A'),(nA,nA+nB,'B'),(nA+nB,nprot,'C')]
    out=[]; i=0
    for l in Path(a.pdb).read_text().splitlines():
        if l.startswith(('ATOM  ','HETATM')):
            ch = next(c for lo,hi,c in bounds if lo<=i<hi) if i<nprot else a.ligc
            rn2 = HIS.get(l[17:20].strip(), l[17:20].strip()).ljust(3)
            l = l[:17] + rn2 + l[20:21] + ch + l[22:]
            i += 1
        out.append(l)
    Path(a.out).write_text('\n'.join(out)+'\n')
    print('stamped %d protein (A=%d B=%d C=%d) + %d ligand atoms -> %s' % (nprot,nA,nB,nC,i-nprot,a.out))

if __name__=='__main__': main()
