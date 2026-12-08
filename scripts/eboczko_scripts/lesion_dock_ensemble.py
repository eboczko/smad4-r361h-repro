#!/usr/bin/env python3
"""Lesion ensemble dock: does a non-covalent ligand (Ro-31-8220 / Go-6983) reach the R361H lesion?

Hypothesis (motivated by the R361C/neoCMG101 paper, Kumari/Mo 2026): the cationic arm of Ro
(amidino-thiouronium) or Go (dimethylaminopropyl) might MIMIC the lost Arg361 guanidinium and
re-engage SMAD3 Asp408 (+Lys409) NON-covalently. A single-frame dock only found weak lesion poses
(Ro -6.08, Go -5.94). This samples ~100 snapshots of the R361H *apo* trajectory (conformational
heterogeneity of the lesion that one frame misses), docks each ligand into a box tightened on the
lesion triad, and measures whether any pose puts a ligand nitrogen -- and specifically a NON-RING
(cationic-arm) nitrogen -- in salt-bridge/H-bond range of Asp408.

100% CPU (Vina + gmx trjconv). Does NOT touch the GPU -- safe to run alongside the GPU campaign.
Resumable: each frame writes its own json; re-running skips finished frames.

Run with the vina-env python (has meeko + rdkit):

    # 1) one-frame gate (prep + dock ONE frame, ~1-2 min) -- confirm receptor prep is clean first:
    /home/rad/miniforge3/envs/vina/bin/python3 lesion_dock_ensemble.py --selftest

    # 2) full ensemble, detached, long output to claude_out:
    setsid nohup /home/rad/miniforge3/envs/vina/bin/python3 -u lesion_dock_ensemble.py --execute \
        > ~/Desktop/claude_out/lesion_dock_$(date +%Y%m%d_%H%M%S).log 2>&1 &
"""
import argparse, datetime, json, math, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np

# ---- paths / tools -------------------------------------------------------------------------------
P3   = Path('/home/rad/Desktop/eboczko/1U7F_WT_R361H_20260911_003300')
GMX  = '/usr/local/gromacs2025.4/bin/gmx'
VINA = '/home/rad/miniforge3/envs/smad_screen/bin/vina'
VPY  = '/home/rad/miniforge3/envs/vina/bin/python3'
MKREC= '/home/rad/miniforge3/envs/vina/bin/mk_prepare_receptor.py'
LIT  = P3/'06_docking/20_literature_benchmarks'
# topology authority for chain/resid/resname of every protein atom (matches the MD exactly)
SHARED = P3/'07_ligand_md/GO_6983_alternatives/cluster_003_S2_142ns_build_20261021_121405/holo/shared'
# R361H apo production, equilibrated 100-200 ns window (same source the campaign builds dock against)
SRC_TPR = P3/'04_R361H/production_100_200ns/md_200ns.tpr'
SRC_XTC = P3/'04_R361H/production_100_200ns/md_200ns.part0002.xtc'

OUTROOT = Path.home()/'Desktop'/'claude_out'
WORKROOT= P3/'06_docking'

# ligands to dock (prepared pdbqt reused from prior docking work)
LIGANDS = {
 'Ro': dict(name='Ro-31-8220', pdbqt=LIT/'site_discovery_v1/inputs/RO_31_8220_p001.pdbqt', arm='amidino-thiouronium'),
 'Go': dict(name='Go-6983',    pdbqt=LIT/'site_discovery_v1/inputs/GO_6983_p001.pdbqt',    arm='dimethylaminopropyl'),
}
# the lesion: B-Arg361(->His) <-> A-Asp408 salt bridge (+ A-Lys409). Author numbering, per chain.
LES_HIS = ('B', 361)          # the mutation residue (His in R361H)
LES_ASP = ('A', 408)          # the lost salt-bridge partner on SMAD3
LES_LYS = ('A', 409)          # adjacent SMAD3 cation the neoCMG101 glue also H-bonded
ASP_CARBOXYL = {'OD1','OD2'}  # Asp carboxylate oxygens
LYS_CATION   = {'NZ'}
# engagement thresholds (N...O / N...N)
SALT_BRIDGE = 3.5             # arm-N ... Asp408-OD at/under this = credible mimic contact
HBOND_FAR   = 4.0             # looser polar-contact cutoff
BRIDGE_CUT  = 4.5             # heavy-atom contact to call a pose "spanning" His361 + Asp408

# docking box: center on the His361/Asp408 lesion, generous enough that the bulky indolylmaleimide
# body can find adjacent surface while the flexible arm reaches Asp408.
BOX_PAD, BOX_MIN, BOX_MAX = 12.0, 20.0, 26.0
SEED = 202610211

AD2EL = {'A':'C','C':'C','N':'N','NA':'N','NS':'N','OA':'O','OS':'O','O':'O','SA':'S','S':'S',
         'HD':'H','H':'H','P':'P','F':'F','CL':'Cl','BR':'Br','I':'I','MG':'Mg','ZN':'Zn','CA':'Ca'}

def die(m): raise SystemExit('FAIL: ' + m)
def sh(cmd, log, stdin=None, cwd=None):
    with open(log,'w') as f:
        r = subprocess.run(list(map(str,cmd)), input=stdin, text=True, stdout=f, stderr=subprocess.STDOUT, cwd=cwd)
    return r.returncode

# ---- protein atom table from the chain itps (chain, resid, resname, atomname) in MD order --------
def itp_table(p, chain):
    rows=[]; sec=''
    for l in Path(p).read_text().splitlines():
        s=l.split(';')[0].strip()
        if s.startswith('['): sec=s.strip('[] ').strip(); continue
        if sec!='atoms' or not s: continue
        w=s.split()
        if len(w)>=5 and w[0].isdigit():
            nm=w[4]; el=nm.lstrip('0123456789')[0]
            rows.append((chain, int(w[2]), w[3], nm, el))
    return rows

def master_table():
    tbl=[]
    for c in 'ABC':
        f=SHARED/('chain_%s.itp'%c)
        if not f.exists(): die('missing %s'%f)
        tbl += itp_table(f, c)
    return tbl   # list of (chain,resid,resname,atomname,element), length == NPROT, in MD atom order

STANDARD_AA={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','ILE','LEU','LYS','MET','PHE',
             'PRO','SER','THR','TRP','TYR','VAL','HID','HIE','HIP','HIS'}
def nonstd_spec(tbl):
    """Residues meeko has no template for (e.g. CHARMM phosphoserine SP2) -> 'chain:resid,...' to delete.
    Computed from the topology, so it is correct for every frame of this system."""
    bad={}
    for ch,rid,rn,nm,el in tbl:
        rn2=HIS_REMAP.get(rn,rn)
        if rn2 not in STANDARD_AA: bad[(ch,rid)]=rn2
    spec=','.join('%s:%d'%(c,r) for (c,r) in sorted(bad))
    return spec, bad

# ---- frame extraction ----------------------------------------------------------------------------
def make_ndx(work, nprot):
    ndx=work/'prot.ndx'
    if not ndx.exists():
        sh([GMX,'make_ndx','-f',SRC_TPR,'-o',ndx],
           work/'make_ndx.log', stdin='keep 0\na 1-%d\nname 1 PROT\nq\n'%nprot) and die('make_ndx')
    return ndx

def dump_frame(work, ndx, t_ps):
    """Dump one frame with the complex reassembled into a single periodic image.
    -pbc mol alone leaves chains in different images (looks like 100+ A apart); the fix is the
    canonical whole -> cluster two-step (same as score_pair.py). Group 0=System, 1=PROT."""
    raw=work/('raw_%d.pdb'%t_ps)
    if raw.exists(): return raw
    whole=work/('whole_%d.gro'%t_ps)
    if not whole.exists():
        rc=sh([GMX,'trjconv','-s',SRC_TPR,'-f',SRC_XTC,'-n',ndx,'-dump',t_ps,'-pbc','whole','-o',whole],
              work/('whole_%d.log'%t_ps), stdin='0\n')                       # output System (all atoms), made whole
        if rc or not whole.exists(): die('trjconv whole %d'%t_ps)
    rc=sh([GMX,'trjconv','-s',SRC_TPR,'-f',whole,'-n',ndx,'-pbc','cluster','-o',raw],
          work/('cluster_%d.log'%t_ps), stdin='1\n1\n')                      # cluster PROT, output PROT -> reassembled complex
    if rc or not raw.exists(): die('trjconv cluster %d'%t_ps)
    return raw

def read_pdb_xyz(pdb):
    xyz=[]
    for l in Path(pdb).read_text().splitlines():
        if l.startswith(('ATOM  ','HETATM')):
            xyz.append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
    return np.array(xyz)

HIS_REMAP={'HSD':'HID','HSE':'HIE','HSP':'HIP','HIS':'HIE'}

def write_chained_pdb(tbl, xyz, out, heavy_only=True):
    """Rewrite the frame with real chain IDs, author resids, and AD/meeko-friendly His names.
    heavy_only drops hydrogens: meeko re-adds polar H itself and CHARMM H names (HN/HT*/etc.)
    are the main source of template mismatches, so heavy-only prep is far more robust."""
    if len(tbl)!=len(xyz): die('table %d vs frame xyz %d'%(len(tbl),len(xyz)))
    lines=[]; prev=None; idx=0
    for (ch,rid,rn,nm,el),p in zip(tbl,xyz):
        if heavy_only and el=='H': continue
        if ch!=prev and prev is not None: lines.append('TER')
        prev=ch; idx+=1
        rn2=HIS_REMAP.get(rn,rn)
        an = nm if len(nm)==4 else ' '+nm            # <=3-char names begin at col 14 (PDB convention)
        # strict PDB columns: name 13-16, resName 18-20, chainID 22, resSeq 23-26, xyz 31-54, element 77-78
        lines.append('ATOM  %5d %-4s%1s%-3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s'
                     %(idx%100000, an[:4], ' ', rn2[:3], ch, rid%10000, ' ', p[0],p[1],p[2], 1.00, 0.00, el.rjust(2)))
    lines.append('TER'); lines.append('END')
    Path(out).write_text('\n'.join(lines)+'\n')

# ---- lesion geometry from the master table + frame coords ----------------------------------------
def lesion_atoms(tbl, xyz):
    def sel(chain, rid, names=None):
        idx=[i for i,(c,r,rn,nm,el) in enumerate(tbl) if c==chain and r==rid and (names is None or nm in names)]
        return idx
    his = sel(*LES_HIS)
    asp = sel(*LES_ASP);  aspO = sel(LES_ASP[0],LES_ASP[1],ASP_CARBOXYL)
    lys = sel(*LES_LYS);  lysN = sel(LES_LYS[0],LES_LYS[1],LYS_CATION)
    names=lambda idx:{tbl[i][2] for i in idx}
    info=dict(
        his_rn=(sorted(names(his))[0] if his else '?'),
        his_n=len(his), asp_n=len(asp), aspO_n=len(aspO), lys_n=len(lys), lysN_n=len(lysN))
    def heavy(idx): return np.array([xyz[i] for i in idx if tbl[i][4]!='H'])
    return dict(his=heavy(his), aspO=np.array([xyz[i] for i in aspO]),
                asp=heavy(asp), lysN=np.array([xyz[i] for i in lysN]), info=info)

def lesion_box(les):
    anchor=np.vstack([les['his'], les['asp']])
    c=anchor.mean(0); span=anchor.max(0)-anchor.min(0)
    size=np.clip(span+BOX_PAD, BOX_MIN, BOX_MAX)
    return c, size

# ---- receptor prep -------------------------------------------------------------------------------
# ---- native AutoDock atom typing (no external tool; vina scoring uses types, ignores charges) -----
AROM={'PHE':{'CG','CD1','CD2','CE1','CE2','CZ'}, 'TYR':{'CG','CD1','CD2','CE1','CE2','CZ'},
      'TRP':{'CG','CD1','CD2','CE2','CE3','CZ2','CZ3','CH2'},
      'HID':{'CG','CD2','CE1'},'HIE':{'CG','CD2','CE1'},'HIP':{'CG','CD2','CE1'},'HIS':{'CG','CD2','CE1'}}
HISN={'HID':{'ND1','NE2'},'HIE':{'ND1','NE2'},'HIS':{'ND1','NE2'}}
def ad_type(rn, nm, el):
    if el=='C': return 'A' if (rn in AROM and nm in AROM[rn]) else 'C'
    if el=='N': return 'NA' if (rn in HISN and nm in HISN[rn]) else 'N'
    if el=='O': return 'OA'
    if el=='S': return 'SA'
    if el=='P': return 'P'
    if el=='H': return 'HD'
    return el[:2]
def write_receptor_native(chained_pdb, out):
    """Build a rigid-receptor PDBQT directly from the (already column-correct, heavy-only) chained PDB:
    keep cols 1-66 verbatim, append charge 0.000 + AutoDock atom type. No templates, no bond perception;
    handles phosphoserine and any CHARMM residue by element."""
    lines=[]; n=0
    for l in Path(chained_pdb).read_text().splitlines():
        if l.startswith('TER'): lines.append('TER'); continue
        if not l.startswith(('ATOM  ','HETATM')): continue
        nm=l[12:16].strip(); rn=l[17:20].strip(); el=(l[76:78].strip() or nm.lstrip('0123456789')[:1])
        base=l[:66] if len(l)>=66 else l.ljust(66)
        lines.append('%s    %6.3f %-2s'%(base, 0.0, ad_type(rn,nm,el))); n+=1
    lines.append('TER')
    Path(out).write_text('\n'.join(lines)+'\n')
    return n

def prep_receptor(chained_pdb, outdir, method, nheavy_expected, del_res=None):
    rec=outdir/'receptor.pdbqt'
    if rec.exists(): return rec
    if method=='native':
        n=write_receptor_native(chained_pdb, rec)
        (outdir/'recstats.txt').write_text('receptor heavy atoms: %d / ~%d expected (native typing)\n'%(n,nheavy_expected))
        return rec if n>0.95*nheavy_expected else None
    if method=='meeko':
        # installed meeko: -o BASENAME, bare -p (writes BASENAME_rigid.pdbqt), -a tolerates bad residues,
        # --delete_residues drops untemplated residues (CHARMM phosphoserine SP2)
        cmd=[VPY, MKREC, '--read_pdb', chained_pdb, '-o', outdir/'receptor', '-p', '-a']
        if del_res: cmd += ['--delete_residues', del_res]
        sh(cmd, outdir/'mkrec.log')
        if not rec.exists():
            alt=outdir/'receptor_rigid.pdbqt'                     # -p appends _rigid
            if alt.exists(): shutil.move(str(alt),str(rec))
    elif method=='obabel':
        sh(['obabel', chained_pdb, '-xr', '-O', rec, '--partialcharge','gasteiger'], outdir/'obabel.log')
    else: die('unknown prep method %s'%method)
    if not rec.exists(): return None
    nheavy=sum(1 for l in rec.read_text().splitlines()
               if l.startswith(('ATOM  ','HETATM')) and l.split()[-1]!='HD' and l.split()[-1]!='H')
    frac=nheavy/max(nheavy_expected,1)
    (outdir/'recstats.txt').write_text('receptor heavy atoms: %d / ~%d expected (%.0f%%)\n'%(nheavy,nheavy_expected,100*frac))
    return rec if frac>0.80 else None

def lesion_survived(rec):
    seen=set()
    for l in Path(rec).read_text().splitlines():
        if l.startswith(('ATOM  ','HETATM')) and len(l)>=26:
            seen.add((l[21], l[22:26].strip()))
    return (LES_ASP[0],str(LES_ASP[1])) in seen and (LES_HIS[0],str(LES_HIS[1])) in seen

# ---- ligand metadata (element + ring flags, order == pdbqt atom order) ---------------------------
def pdbqt_atom_lines(p):
    return [l for l in Path(p).read_text().splitlines() if l.startswith(('ATOM  ','HETATM'))]
def ad_element(line):
    t=line.split()[-1].strip()
    return AD2EL.get(t.upper(), t[0])

BIG_EL={'S','P','CL','BR','I'}
def ring_nodes(adj):
    """Ring nodes = those incident to a non-bridge edge (removal still leaves the ends connected)."""
    ring=set()
    edges=[(u,v) for u in adj for v in adj[u] if u<v]
    for u,v in edges:
        seen={u}; stack=[u]; found=False
        while stack and not found:
            x=stack.pop()
            for y in adj[x]:
                if (x==u and y==v) or (x==v and y==u): continue   # skip this one edge
                if y==v: found=True; break
                if y not in seen: seen.add(y); stack.append(y)
        if found: ring.add(u); ring.add(v)
    return ring

def ligand_meta(pdbqt):
    """Element + ring membership per pdbqt atom, from the ligand's OWN 3D geometry (no RDKit, no
    atom-order coupling). Ring perception uses HEAVY atoms only (hydrogens are terminal and only
    add spurious H-bond-distance 'bonds'). Non-ring N == cationic arm (Ro amidine, Go dimethylamino)."""
    lines=pdbqt_atom_lines(pdbqt)
    el=[ad_element(l) for l in lines]; M=len(lines)
    xyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in lines])
    heavy=[i for i in range(M) if el[i]!='H']
    adj={i:set() for i in heavy}
    for a in range(len(heavy)):
        for b in range(a+1,len(heavy)):
            i,j=heavy[a],heavy[b]
            d=float(np.sqrt(((xyz[i]-xyz[j])**2).sum()))
            cut=2.2 if (el[i].upper() in BIG_EL or el[j].upper() in BIG_EL) else 1.9
            if 0.4<d<=cut: adj[i].add(j); adj[j].add(i)
    ring=ring_nodes(adj)
    allN=[i for i in range(M) if el[i]=='N']
    armN=[i for i in allN if i not in ring]
    return dict(M=M, el=el, allN=allN, armN=armN, ring_ok=True, names=[l[12:16].strip() for l in lines])

# ---- docking + pose parsing ----------------------------------------------------------------------
def dock(rec, ligpdbqt, center, size, outdir, exh, nmodes, cpu):
    poses=outdir/'poses.pdbqt'
    if poses.exists(): return poses
    box=outdir/'box.txt'
    box.write_text('center_x=%.3f\ncenter_y=%.3f\ncenter_z=%.3f\nsize_x=%.1f\nsize_y=%.1f\nsize_z=%.1f\n'
                   %(center[0],center[1],center[2],size[0],size[1],size[2]))
    rc=sh([VINA,'--receptor',rec,'--ligand',ligpdbqt,'--config',box,'--scoring','vina',
           '--cpu',cpu,'--seed',SEED,'--exhaustiveness',exh,'--num_modes',nmodes,'--out',poses],
          outdir/'vina.log')
    if rc or not poses.exists(): die('vina failed (see %s)'%(outdir/'vina.log'))
    return poses

def parse_poses(poses):
    out=[]; score=None; coords=[]
    for l in Path(poses).read_text().splitlines():
        if l.startswith('REMARK VINA RESULT'):
            score=float(l.split(':')[1].split()[0])
        elif l.startswith(('ATOM  ','HETATM')):
            coords.append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
        elif l.startswith('ENDMDL'):
            out.append((score, np.array(coords))); score=None; coords=[]
    return out   # list of (vina_score, coords[M,3])

def dmin(a, b):
    if len(a)==0 or len(b)==0: return float('nan')
    return float(np.sqrt(((a[:,None,:]-b[None,:,:])**2).sum(2)).min())

def pose_metrics(coords, meta, les):
    N  = coords[meta['allN']] if meta['allN'] else np.empty((0,3))
    AN = coords[meta['armN']] if meta['armN'] else np.empty((0,3))
    heavy = coords[[i for i in range(meta['M']) if meta['el'][i]!='H']]
    return dict(
        d_anyN_asp = dmin(N,  les['aspO']),
        d_armN_asp = dmin(AN, les['aspO']) if meta['armN'] else float('nan'),
        d_armN_lys = dmin(AN, les['lysN']) if (meta['armN'] and len(les['lysN'])) else float('nan'),
        d_lig_asp  = dmin(heavy, les['aspO']),
        d_lig_his  = dmin(heavy, les['his']),
    )

# ---- per-frame worker ----------------------------------------------------------------------------
def process_frame(work, ndx, tbl, t_ps, ligs, metas, prep_method, exh, nmodes, cpu, nheavy, del_res):
    fdir=work/('frames')/('f_%06d'%t_ps); fdir.mkdir(parents=True, exist_ok=True)
    done=fdir/'frame.json'
    if done.exists():
        try: return json.loads(done.read_text())
        except Exception: pass
    raw=dump_frame(work, ndx, t_ps)
    xyz=read_pdb_xyz(raw)
    tbl_n=len(tbl)
    if len(xyz)!=tbl_n: die('frame %d has %d atoms, table %d'%(t_ps,len(xyz),tbl_n))
    chained=fdir/'frame_chained.pdb'; write_chained_pdb(tbl, xyz, chained)
    les=lesion_atoms(tbl, xyz); center,size=lesion_box(les)
    rec=prep_receptor(chained, fdir, prep_method, nheavy, del_res)
    if rec is None: die('receptor prep lost too many atoms on frame %d (see %s)'%(t_ps,fdir/'recstats.txt'))
    res={'t_ps':t_ps,'center':list(map(float,center)),'size':list(map(float,size)),'ligands':{}}
    for key in ligs:
        od=fdir/key; od.mkdir(exist_ok=True)
        poses=dock(rec, LIGANDS[key]['pdbqt'], center, size, od, exh, nmodes, cpu)
        rows=[]
        for mode,(score,coords) in enumerate(parse_poses(poses),1):
            if coords.shape[0]!=metas[key]['M']:
                die('%s pose %d atom count %d != %d'%(key,mode,coords.shape[0],metas[key]['M']))
            m=pose_metrics(coords, metas[key], les); m.update(mode=mode, score=score); rows.append(m)
        res['ligands'][key]=rows
        # keep the frame's best mimic pose coords for later inspection
        best=min((r for r in rows), key=lambda r:(r['d_armN_asp'] if r['d_armN_asp']==r['d_armN_asp'] else r['d_anyN_asp']), default=None)
        if best is not None:
            res['ligands'][key+'_bestpose']=best['mode']
    done.write_text(json.dumps(res))
    print('  frame %6d ps: box c=(%.1f,%.1f,%.1f) s=(%.0f,%.0f,%.0f) | '%(t_ps,*center,*size)
          + ' | '.join('%s best armN-Asp=%.2f anyN-Asp=%.2f score=%.2f'
            %(k, min((r['d_armN_asp'] for r in res['ligands'][k] if r['d_armN_asp']==r['d_armN_asp']), default=float('nan')),
                 min(r['d_anyN_asp'] for r in res['ligands'][k]),
                 min(r['score'] for r in res['ligands'][k])) for k in ligs), flush=True)
    return res

# ---- self test -----------------------------------------------------------------------------------
def selftest(args):
    print('=== SELFTEST: one frame, one ligand (Ro) ===', flush=True)
    tbl=master_table(); nprot=len(tbl)
    nheavy=sum(1 for r in tbl if r[4]!='H')
    print('protein atoms (itp): %d  (heavy %d)'%(nprot,nheavy), flush=True)
    ts=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    work=WORKROOT/('23_lesion_ensemble_dock_SELFTEST_'+ts); work.mkdir(parents=True)
    ndx=make_ndx(work, nprot)
    t=args.selftest_ps
    raw=dump_frame(work, ndx, t); xyz=read_pdb_xyz(raw)
    print('frame %d: %d atoms (expect %d) -> %s'%(t,len(xyz),nprot,'OK' if len(xyz)==nprot else 'MISMATCH'), flush=True)
    if len(xyz)!=nprot: die('atom count mismatch; cannot proceed')
    les=lesion_atoms(tbl, xyz); i=les['info']
    print('lesion residues from topology: %s%d=%s (heavy %d) | %s%d=ASP carboxyl O %d | %s%d=LYS NZ %d'
          %(LES_HIS[0],LES_HIS[1],i['his_rn'],i['his_n'],LES_ASP[0],LES_ASP[1],i['aspO_n'],LES_LYS[0],LES_LYS[1],i['lysN_n']), flush=True)
    if i['his_n']==0 or i['aspO_n']==0: die('lesion residues not found -- numbering/chain assumption wrong; see above')
    dha=dmin(les['his'],les['aspO'])
    print('His361(B)...Asp408(A) carboxyl min dist this frame: %.2f A'%dha, flush=True)
    if dha>30: die('complex still split across PBC (%.1f A) -- whole/cluster reassembly failed'%dha)
    c,s=lesion_box(les); print('box center (%.2f,%.2f,%.2f) size (%.1f,%.1f,%.1f)'%(*c,*s), flush=True)
    chained=work/'frame_chained.pdb'; write_chained_pdb(tbl, xyz, chained)
    del_res,bad=nonstd_spec(tbl)
    if bad: print('untemplated residues deleted from receptor: %s'%del_res, flush=True)
    fdir=work/'test'; fdir.mkdir()
    rec=prep_receptor(chained, fdir, args.prep, nheavy, del_res)
    print((fdir/'recstats.txt').read_text().strip() if (fdir/'recstats.txt').exists() else 'no recstats', flush=True)
    if rec is None:
        logf=fdir/('mkrec.log' if args.prep=='meeko' else 'obabel.log')
        print('RECEPTOR PREP FAILED or lost >20%% of atoms with method=%s.'%args.prep, flush=True)
        if logf.exists():
            tail=logf.read_text().splitlines()[-25:]
            print('--- last %d lines of %s ---'%(len(tail),logf.name), flush=True)
            print('\n'.join(tail), flush=True)
            print('--- end ---', flush=True)
        print('  -> if meeko is unhappy with the CHARMM structure, retry:  --selftest --prep obabel', flush=True)
        die('receptor prep gate failed')
    print('lesion residues present in receptor.pdbqt: %s'%lesion_survived(rec), flush=True)
    meta=ligand_meta(LIGANDS['Ro']['pdbqt'])
    print('Ro ligand: %d pdbqt atoms | %d N total | %d non-ring(arm) N | ring perception: %s'
          %(meta['M'],len(meta['allN']),len(meta['armN']),'OK' if meta['ring_ok'] else 'UNAVAILABLE (any-N metric only)'), flush=True)
    poses=dock(rec, LIGANDS['Ro']['pdbqt'], c, s, fdir, args.exhaustiveness, args.num_modes, args.cpu)
    rows=parse_poses(poses); print('Ro docked: %d poses, best score %.2f'%(len(rows),min(r[0] for r in rows)), flush=True)
    m=pose_metrics(rows[0][1], meta, les)
    print('top pose: score %.2f | arm-N..Asp408 %.2f | any-N..Asp408 %.2f | lig..His361 %.2f A'
          %(rows[0][0], m['d_armN_asp'], m['d_anyN_asp'], m['d_lig_his']), flush=True)
    print('\nSELFTEST PASSED. If the lesion residues, atom counts, and receptor coverage look right,', flush=True)
    print('launch the full run with --execute (prep method: %s).'%args.prep, flush=True)

# ---- full ensemble -------------------------------------------------------------------------------
def nan_min(vals):
    v=[x for x in vals if x==x]
    return min(v) if v else float('nan')

def execute(args):
    OUTROOT.mkdir(exist_ok=True)
    tbl=master_table(); nprot=len(tbl); nheavy=sum(1 for r in tbl if r[4]!='H')
    ligs=list(LIGANDS) if args.ligands=='both' else [args.ligands]
    metas={k:ligand_meta(LIGANDS[k]['pdbqt']) for k in ligs}
    for k in ligs:
        print('%s: %d atoms, %d N (%d non-ring arm N), ring perception %s'
              %(k,metas[k]['M'],len(metas[k]['allN']),len(metas[k]['armN']),'OK' if metas[k]['ring_ok'] else 'OFF'), flush=True)
    del_res,bad=nonstd_spec(tbl)
    if bad: print('untemplated residues deleted from receptor (all frames): %s'%del_res, flush=True)
    times=list(range(args.start_ps, args.end_ps+1, args.step_ps))
    ts=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    work=WORKROOT/('23_lesion_ensemble_dock_'+ts); work.mkdir(parents=True)
    (work/'params.json').write_text(json.dumps(dict(times=[times[0],times[-1],args.step_ps],ligs=ligs,
        exh=args.exhaustiveness,nmodes=args.num_modes,prep=args.prep,src=str(SRC_XTC)),indent=2))
    ndx=make_ndx(work, nprot)
    print('=== lesion ensemble dock: %d frames (%d-%d ns, every %d ps) x %d ligands ==='
          %(len(times),times[0]//1000,times[-1]//1000,args.step_ps,len(ligs)), flush=True)
    print('work dir: %s'%work, flush=True)
    allres=[]
    for t in times:
        allres.append(process_frame(work, ndx, tbl, t, ligs, metas, args.prep,
                                     args.exhaustiveness, args.num_modes, args.cpu, nheavy, del_res))
    aggregate(work, allres, ligs, metas, tbl)

def aggregate(work, allres, ligs, metas, tbl):
    import csv
    csvp=work/'lesion_dock_poses.csv'
    with open(csvp,'w',newline='') as f:
        w=csv.writer(f); w.writerow(['ligand','frame_ps','mode','vina_score','d_armN_asp408','d_anyN_asp408',
                                     'd_armN_lys409','d_lig_asp408','d_lig_his361','bridges_lesion','mimic_contact'])
        for r in allres:
            for k in ligs:
                for p in r['ligands'][k]:
                    bridges = (p['d_lig_his']<=BRIDGE_CUT) and (p['d_lig_asp']<=BRIDGE_CUT)
                    mimic   = (p['d_armN_asp']==p['d_armN_asp'] and p['d_armN_asp']<=SALT_BRIDGE)
                    w.writerow([k,r['t_ps'],p['mode'],'%.2f'%p['score'],
                                '%.2f'%p['d_armN_asp'] if p['d_armN_asp']==p['d_armN_asp'] else '',
                                '%.2f'%p['d_anyN_asp'],
                                '%.2f'%p['d_armN_lys'] if p['d_armN_lys']==p['d_armN_lys'] else '',
                                '%.2f'%p['d_lig_asp'],'%.2f'%p['d_lig_his'],int(bridges),int(mimic)])
    # per-ligand summary + save best mimic pose as a receptor+ligand PDB
    L=['=== LESION ENSEMBLE DOCK -- SUMMARY ===',
       'source: %s (R361H apo)'%SRC_XTC.name,
       'frames: %d | lesion box on His%d(%s)/Asp%d(%s)+Lys%d(%s)'
       %(len(allres),LES_HIS[1],LES_HIS[0],LES_ASP[1],LES_ASP[0],LES_LYS[1],LES_LYS[0]),
       'thresholds: mimic = arm-N..Asp408 <= %.1f A ; bridge = lig within %.1f A of BOTH His361 & Asp408'%(SALT_BRIDGE,BRIDGE_CUT),
       '']
    for k in ligs:
        poses=[(r['t_ps'],p) for r in allres for p in r['ligands'][k]]
        best_score=min(p['score'] for _,p in poses)
        best_arm = nan_min(p['d_armN_asp'] for _,p in poses)
        best_anyN= min(p['d_anyN_asp'] for _,p in poses)
        n_mimic  = sum(1 for _,p in poses if p['d_armN_asp']==p['d_armN_asp'] and p['d_armN_asp']<=SALT_BRIDGE)
        n_bridge = sum(1 for _,p in poses if p['d_lig_his']<=BRIDGE_CUT and p['d_lig_asp']<=BRIDGE_CUT)
        frames_with_mimic = len({t for t,p in poses if p['d_armN_asp']==p['d_armN_asp'] and p['d_armN_asp']<=SALT_BRIDGE})
        # best pose = closest arm-N to Asp408 among poses within 2 kcal/mol of this ligand's best score
        cand=[(t,p) for t,p in poses if p['score']<=best_score+2.0 and p['d_armN_asp']==p['d_armN_asp']]
        bt=min(cand, key=lambda tp:tp[1]['d_armN_asp'], default=(None,None))
        L += ['%s (%s; arm = %s):'%(k, LIGANDS[k]['name'], LIGANDS[k]['arm']),
              '  best Vina score (any pose)          : %.2f kcal/mol'%best_score,
              '  closest arm-N -> Asp408 (ensemble)  : %.2f A'%best_arm,
              '  closest any ligand N -> Asp408      : %.2f A'%best_anyN,
              '  poses with mimic contact (<= %.1f A) : %d'%(SALT_BRIDGE,n_mimic),
              '  frames with >=1 mimic pose          : %d / %d'%(frames_with_mimic,len(allres)),
              '  poses spanning His361+Asp408        : %d'%n_bridge]
        if bt[0] is not None:
            L += ['  best mimic pose: frame %d ps, score %.2f, arm-N..Asp408 %.2f A  -> %s'
                  %(bt[0], bt[1]['score'], bt[1]['d_armN_asp'], 'best_pose_%s.pdb'%k)]
            save_pose_pdb(work, k, bt[0], bt[1]['mode'], tbl)
        else:
            L += ['  (no scored pose placed a ring-free arm nitrogen near Asp408 -- arm does NOT reach the lesion)']
        L += ['']
    verdict = 'A credible non-covalent arm->Asp408 mimic pose EXISTS -- worth an MD test.' \
              if any(any(p['d_armN_asp']==p['d_armN_asp'] and p['d_armN_asp']<=SALT_BRIDGE
                         for r in allres for p in r['ligands'][k]) for k in ligs) \
              else 'No ligand arm reaches Asp408 in any frame -- supports an ALLOSTERIC (not lesion-mimic) mechanism.'
    L += ['VERDICT: '+verdict,'','full per-pose table: %s'%csvp]
    txt='\n'.join(L)+'\n'
    (work/'lesion_dock_summary.txt').write_text(txt)
    shutil.copy2(work/'lesion_dock_summary.txt', OUTROOT/'lesion_dock_summary.txt')
    shutil.copy2(csvp, OUTROOT/'lesion_dock_poses.csv')
    print('\n'+txt, flush=True)
    print('summary + csv copied to %s'%OUTROOT, flush=True)

def save_pose_pdb(work, key, t_ps, mode, tbl):
    fdir=work/'frames'/('f_%06d'%t_ps)
    chained=(fdir/'frame_chained.pdb').read_text().splitlines()
    poses=parse_poses(fdir/key/'poses.pdbqt')
    coords=poses[mode-1][1]
    lig=pdbqt_atom_lines(LIGANDS[key]['pdbqt'])
    out=[l for l in chained if l.startswith(('ATOM  ','TER'))]
    for j,(l,p) in enumerate(zip(lig,coords),1):
        nm=l[12:16]; el=ad_element(l)
        out.append('HETATM%5d %4s %3s L%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s'
                   %(j%100000, nm, 'LIG', 1, p[0],p[1],p[2], el.rjust(2)))
    out+=['TER','END']
    (work/('best_pose_%s.pdb'%key)).write_text('\n'.join(out)+'\n')

# ---- cli -----------------------------------------------------------------------------------------
def main():
    ap=argparse.ArgumentParser()
    g=ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--selftest', action='store_true')
    g.add_argument('--execute', action='store_true')
    ap.add_argument('--prep', choices=['native','meeko','obabel'], default='native')
    ap.add_argument('--ligands', choices=['both','Ro','Go'], default='both')
    ap.add_argument('--start-ps', type=int, default=101000, dest='start_ps')
    ap.add_argument('--end-ps',   type=int, default=200000, dest='end_ps')
    ap.add_argument('--step-ps',  type=int, default=1000,   dest='step_ps')
    ap.add_argument('--selftest-ps', type=int, default=150000, dest='selftest_ps')
    ap.add_argument('--exhaustiveness', type=int, default=16)
    ap.add_argument('--num-modes', type=int, default=10, dest='num_modes')
    ap.add_argument('--cpu', type=int, default=8)
    a=ap.parse_args()
    for p in (SRC_TPR,SRC_XTC,SHARED,Path(VINA)):
        if not Path(p).exists(): die('missing %s'%p)
    if a.selftest: selftest(a)
    else: execute(a)

if __name__=='__main__':
    main()
