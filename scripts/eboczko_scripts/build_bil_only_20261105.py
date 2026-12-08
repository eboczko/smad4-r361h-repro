import sys; sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts')
import build_fda_s2_20261103 as B
NEW=B.P3/'07_ligand_md/fda_cgenff_20261105'
B.SYS['BIL_S2_142']=dict(resn='BIL',oldmol='BIL',nlig=71,site='S2',fr=142,recon=None,
   dock=NEW/'bilastine/bilastine.pdbqt', itp=NEW/'bilastine/bil.itp', prm=NEW/'bilastine/bil.prm')
try: B.build('BIL_S2_142')
except BaseException as e: import traceback; print('STOP BIL',repr(e)); traceback.print_exc()
