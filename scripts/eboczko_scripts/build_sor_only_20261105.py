import sys; sys.path.insert(0,'/home/rad/Desktop/eboczko/scripts')
import build_fda_s2_20261103 as B
NEW=B.P3/'07_ligand_md/fda_cgenff_20261105'
B.SYS['SOR_S2_142']=dict(resn='SOR',oldmol='SOR',nlig=48,site='S2',fr=142,recon=None,
   dock=NEW/'sorafenib/sorafenib.pdbqt', itp=NEW/'sorafenib/sor.itp', prm=NEW/'sorafenib/sor.prm')
try: B.build('SOR_S2_142')
except BaseException as e: import traceback; print('STOP SOR',repr(e)); traceback.print_exc()
