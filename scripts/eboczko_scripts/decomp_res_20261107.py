import sys, os, subprocess, importlib
sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts')
S=importlib.import_module('score_pair_win_20261027')
GB=S.GB; GMX=S.gmx()
GEN="&general\n startframe=1,endframe=%d,interval=5,temperature=310,PBRadii=3,\n/\n"
GBNL="&gb\n igb=5,intdiel=1.0,extdiel=78.5,saltcon=0.15,\n/\n"
DEC='&decomp\n idecomp=1, dec_verbose=0, print_res="within 6",\n/\n'   # per-residue (was idecomp=4 pairwise)
KEY=('234','249','263','265','268','273','274','288','292','361','399','401','404','408','537','541','546')
def nframes(xtc):
    e=subprocess.run([GMX,'check','-f',xtc],capture_output=True,text=True).stderr
    for l in e.splitlines():
        if 'Coords' in l: return int(l.split()[1])
    return 0
def run_decomp(label, job):
    job=os.path.abspath(job); need=['complex.tpr','reference.pdb','groups.ndx','analysis.xtc','topol.top']
    miss=[f for f in need if not os.path.exists(os.path.join(job,f))]
    if miss: print(label,"MISSING",miss); return
    nf=nframes(os.path.join(job,'analysis.xtc'))
    open(os.path.join(job,'mmpbsa_res.in'),'w').write("per-residue decomp\n"+GEN%nf+GBNL+DEC)
    cmd=['conda','run','--no-capture-output','-p',GB,'gmx_MMPBSA','-O','-i','mmpbsa_res.in',
         '-cs','complex.tpr','-cr',os.path.join(os.path.dirname(job),'full_protein_B_vs_AC','reference.pdb'),'-ci','groups.ndx','-cg','1','2','-ct','analysis.xtc',
         '-cp','topol.top','-o','RES_SUMMARY.dat','-eo','RES_SUMMARY.csv',
         '-do','DECOMP_RES.dat','-deo','DECOMP_RES.csv','-nogui']
    print("==",label,"nframes",nf,"-> per-residue decomp in",job,flush=True)
    r=subprocess.run(cmd,cwd=job,capture_output=True,text=True)
    open(os.path.join(job,'decomp_res.log'),'w').write(r.stdout+"\n====STDERR====\n"+r.stderr)
    dp=os.path.join(job,'DECOMP_RES.dat'); print(label,"exit",r.returncode,"->",dp,flush=True)
    if os.path.exists(dp):
        print("---- %s key-residue per-residue TOTAL rows ----"%label)
        for l in open(dp):
            if any((' '+k in l or ':'+k in l or k+' ' in l) for k in KEY): print("  "+l.rstrip())
if __name__=='__main__':
    for a in sys.argv[1:]:
        label,job=a.split('=',1); run_decomp(label,job)
