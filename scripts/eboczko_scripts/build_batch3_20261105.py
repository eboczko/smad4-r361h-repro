import sys; sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts')
import build_fda_s2_20261103 as B
NEW=B.P3/'07_ligand_md/fda_cgenff_20261105'
B.SYS['IMT_S2_142']=dict(resn='IMT',oldmol='IMT',nlig=68,site='S2',fr=142,recon=None,
   dock=NEW/'imatinib/imatinib.pdbqt', itp=NEW/'imatinib/imt.itp', prm=NEW/'imatinib/imt.prm')
B.SYS['SOR_S2_142']=dict(resn='SOR',oldmol='SOR',nlig=48,site='S2',fr=142,recon=None,
   dock=NEW/'sorafenib/sorafenib.pdbqt', itp=NEW/'sorafenib/sor.itp', prm=NEW/'sorafenib/sor.prm')
B.SYS['BIL_S2_142']=dict(resn='BIL',oldmol='BIL',nlig=71,site='S2',fr=142,recon=None,
   dock=NEW/'bilastine/bilastine.pdbqt', itp=NEW/'bilastine/bil.itp', prm=NEW/'bilastine/bil.prm')
for k in ['IMT_S2_142','SOR_S2_142','BIL_S2_142']:
    try: B.build(k)
    except Exception as e:
        import traceback; print('FAIL',k,repr(e),flush=True); traceback.print_exc()
print('BATCH3 BUILD LOOP DONE',flush=True)
