import sys, os, subprocess, importlib
sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts')
S=importlib.import_module('score_pair_win_20261027')
GB=S.GB; GMX=S.gmx()
GEN="&general\n startframe=1,endframe=%d,interval=1,temperature=310,PBRadii=3,\n/\n"
GBNL="&gb\n igb=5,intdiel=1.0,extdiel=78.5,saltcon=0.15,\n/\n"
DEC='&decomp\n idecomp=4, dec_verbose=3, print_res="within 6",\n/\n'
KEY=('268','288','292','537','541','546','399','361','408','249','401','234')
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
    open(os.path.join(job,'mmpbsa_decomp.in'),'w').write("decomp pairwise\n"+GEN%nf+GBNL+DEC)
    cmd=['conda','run','--no-capture-output','-p',GB,'gmx_MMPBSA','-O','-i','mmpbsa_decomp.in',
         '-cs','complex.tpr','-cr','reference.pdb','-ci','groups.ndx','-cg','1','2','-ct','analysis.xtc',
         '-cp','topol.top','-o','DECOMP_SUMMARY.dat','-eo','DECOMP_SUMMARY.csv',
         '-do','DECOMP_PAIRS.dat','-deo','DECOMP_PAIRS.csv','-nogui']
    print("==",label,"nframes",nf,"-> gmx_MMPBSA decomp in",job)
    r=subprocess.run(cmd,cwd=job,capture_output=True,text=True)
    open(os.path.join(job,'decomp.log'),'w').write(r.stdout+"\n====STDERR====\n"+r.stderr)
    dp=os.path.join(job,'DECOMP_PAIRS.dat'); print(label,"exit",r.returncode,"->",dp)
    if os.path.exists(dp):
        print("---- %s key-residue pair rows ----"%label)
        for l in open(dp):
            if any(k in l for k in KEY) and ('->' in l or '|' in l or 'R ' in l): print(l.rstrip())
if __name__=='__main__':
    for a in sys.argv[1:]:
        label,job=a.split('=',1); run_decomp(label,job)
