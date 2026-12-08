#!/usr/bin/env python3
# finish_fda.py <build_dir> <RESN> [server_ff_dir]
# backfill bonded params (realpath + pp.top ground truth) -> ions -> genion(NA/CL) -> ndx -> em.tpr
import sys, re, os, subprocess, shutil, glob
GMX="/usr/local/gromacs2025.4/bin/gmx"
EM_SRC="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/GO_6983_alternatives/goalpha_mut178_run/preparation_20261020_085603_156522/holo/em.mdp"
FDACG="/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300/07_ligand_md/fda_cgenff_20261103"
LIGMAP={"NIL":"nilotinib","ZAV":"zavegepant","TEP":"tepotinib"}
if len(sys.argv)<3: sys.exit("usage: finish_fda.py <build_dir> <RESN> [server_ff_dir]")
BUILD, RESN = sys.argv[1], sys.argv[2]
PREP=os.path.join(BUILD,"prep")
if not os.path.isfile(os.path.join(PREP,"solv.gro")): sys.exit("ERROR: %s/solv.gro missing"%PREP)
if os.path.isfile(os.path.join(PREP,"em.tpr")): print("em.tpr already present -> %s complete"%RESN); sys.exit(0)
NILP=os.path.realpath(os.path.join(PREP,"shared","%s_parameters.itp"%RESN))
if len(sys.argv)>=4: SRVFF=sys.argv[3]
else:
    cand=glob.glob(os.path.join(FDACG,"%s*_gromacs"%LIGMAP.get(RESN,RESN.lower()),"charmm36.ff"))
    SRVFF=cand[0] if cand else ""
SRV=([os.path.join(SRVFF,"ffbonded.itp")]+glob.glob(os.path.join(SRVFF,"*_ffbonded.itp"))) if SRVFF else []
print("prep:",PREP,"\nparams(realpath):",NILP,"\nserver ff:",SRV or "(none)")
def parse(path):
    d={};cur=None
    for raw in open(path):
        s=raw.split(';')[0].strip()
        if not s: continue
        m=re.match(r'\[\s*(\S+)\s*\]',s)
        if m: cur=m.group(1).lower(); d.setdefault(cur,[]); continue
        if cur: d[cur].append((s.split(),raw.rstrip('\n')))
    return d
def run(a, inp=None): return subprocess.run([GMX]+a, cwd=PREP, input=inp, capture_output=True, text=True)
def eq(a,b): return a==b or a=='X' or b=='X'
def ordm(e,q): return len(e)==len(q) and (all(eq(x,y) for x,y in zip(e,q)) or all(eq(x,y) for x,y in zip(e,q[::-1])))
def missing():
    run(["grompp","-f","ions.mdp","-c","solv.gro","-p","topol.top","-o","junk.tpr","-pp","pp.top","-maxwarn","2"])
    pp=os.path.join(PREP,"pp.top")
    if not os.path.isfile(pp): return None
    bt=[];at=[];dt=[];mols={};cur=None;cm=None
    for raw in open(pp):
        s=raw.split(';')[0].strip()
        if not s: continue
        m=re.match(r'\[\s*(\S+)\s*\]',s)
        if m: cur=m.group(1).lower(); continue
        t=s.split()
        if cur=='bondtypes': bt.append(t)
        elif cur=='angletypes': at.append(t)
        elif cur=='dihedraltypes': dt.append(t)
        elif cur=='moleculetype': cm=t[0]; mols[cm]={'atoms':{},'bonds':[],'angles':[],'dih':[]}
        elif cur=='atoms' and cm: mols[cm]['atoms'][t[0]]=t[1]
        elif cur=='bonds' and cm: mols[cm]['bonds'].append(t)
        elif cur=='angles' and cm: mols[cm]['angles'].append(t)
        elif cur=='dihedrals' and cm: mols[cm]['dih'].append(t)
    if RESN not in mols: print("WARN: %s not in pp.top mols=%s"%(RESN,list(mols.keys()))); return {}
    A=mols[RESN]['atoms']
    def pres(tbl,q,n): return any(len(e)>=n and ordm(e[:n],q) for e in tbl)
    nd={'bondtypes':[],'angletypes':[],'dihedraltypes':[]}
    for e in mols[RESN]['bonds']:
        q=[A[e[0]],A[e[1]]]
        if not pres(bt,q,2): nd['bondtypes'].append(q)
    for e in mols[RESN]['angles']:
        q=[A[e[0]],A[e[1]],A[e[2]]]
        if not pres(at,q,3): nd['angletypes'].append(q)
    for e in mols[RESN]['dih']:
        q=[A[e[0]],A[e[1]],A[e[2]],A[e[3]]]
        if not pres(dt,q,4): nd['dihedraltypes'].append(q)
    return nd
nd=missing()
if nd is None: sys.exit("ERROR: pp.top not written")
print("missing tuples:",{k:len(v) for k,v in nd.items()})
if any(nd.values()):
    if not SRV: sys.exit("ERROR: backfill needed but no server ff; pass it explicitly")
    srv={'bondtypes':[],'angletypes':[],'dihedraltypes':[]}
    for p in SRV:
        if os.path.isfile(p):
            s=parse(p)
            for k in srv: srv[k]+=s.get(k,[])
    def lookup(sec,q,n):
        ex=[raw for toks,raw in srv[sec] if len(toks)>=n and 'X' not in toks[:n] and ordm(toks[:n],q)]
        return ex if ex else [raw for toks,raw in srv[sec] if len(toks)>=n and ordm(toks[:n],q)]
    pull={'bondtypes':[],'angletypes':[],'dihedraltypes':[]};ms=[]
    for sec,n in (('bondtypes',2),('angletypes',3),('dihedraltypes',4)):
        for q in nd[sec]:
            ls=lookup(sec,q,n)
            if ls: pull[sec]+=ls
            else: ms.append((sec,q))
    def dd(xs):
        s=set();o=[]
        for x in xs:
            if x not in s: s.add(x);o.append(x)
        return o
    pull={k:dd(v) for k,v in pull.items()}
    print("pulled:",{k:len(v) for k,v in pull.items()}," missing-in-server:",ms)
    if ms: sys.exit("ABORT: tuples absent from server ff: %s"%ms)
    if 'exact-tuple backfill' not in open(NILP).read():
        shutil.copy(NILP,NILP+".bak_finish")
        with open(NILP,'a') as f:
            f.write("\n; exact-tuple backfill from server ff\n")
            for sec in ('bondtypes','angletypes','dihedraltypes'):
                if pull[sec]:
                    f.write("[ %s ]\n"%sec)
                    for l in pull[sec]: f.write(l+"\n")
        print("backfill appended")
    nd2=missing()
    if nd2 and any(nd2.values()): sys.exit("STILL missing after backfill: %s"%{k:len(v) for k,v in nd2.items()})
    print("ions topology clean")
r=run(["grompp","-f","ions.mdp","-c","solv.gro","-p","topol.top","-o","ions.tpr","-maxwarn","2"])
if not os.path.isfile(os.path.join(PREP,"ions.tpr")): sys.exit("grompp ions failed:\n"+"\n".join(r.stderr.splitlines()[-12:]))
r=run(["genion","-s","ions.tpr","-o","start.gro","-p","topol.top","-pname","NA","-nname","CL","-conc","0.15","-neutral","-seed","202610211"], inp="SOL\n")
if not os.path.isfile(os.path.join(PREP,"start.gro")): sys.exit("genion failed:\n"+"\n".join(r.stderr.splitlines()[-12:]))
_g=os.path.join(PREP,"start.gro"); _L=open(_g).read().splitlines(); _n=int(_L[1]); _A=_L[2:2+_n]
_SOLV={"SOL","NA","CL","SOD","CLA","POT","K","WAT","TIP3","HOH"}; _so=[]; _sv=[]
for _i,_l in enumerate(_A,1):
    (_sv if _l[5:10].strip() in _SOLV else _so).append(_i)
def _grp(nm,idx):
    _s="[ %s ]\n"%nm
    for _j in range(0,len(idx),15): _s+=" ".join(str(x) for x in idx[_j:_j+15])+"\n"
    return _s
open(os.path.join(PREP,"groups.ndx"),"w").write(_grp("Solute",_so)+_grp("Solvent",_sv))
if not os.path.isfile(os.path.join(PREP,"em.mdp")): shutil.copy(EM_SRC, os.path.join(PREP,"em.mdp"))
r=run(["grompp","-f","em.mdp","-c","start.gro","-r","start.gro","-n","groups.ndx","-p","topol.top","-o","em.tpr","-maxwarn","2"])
ok=os.path.isfile(os.path.join(PREP,"em.tpr"))
print("em.tpr:",("OK %d bytes"%os.path.getsize(os.path.join(PREP,"em.tpr"))) if ok else "FAILED")
if not ok: print("\n".join(r.stderr.splitlines()[-15:]))
