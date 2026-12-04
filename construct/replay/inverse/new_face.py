import os,sys
from pathlib import Path
where=Path(__file__).resolve().parent
os.chdir(where.parent/'refine-independent');sys.path.insert(0,str(Path.cwd()))
s=Path('reduced.py').read_text().split("if __name__=='__main__':")[0].replace('.000103,','stab,').replace('3.0e-7,','margin,').replace('3e-10:','6e-13:').replace('f[0]+1e-12','f[0]+1.5e-13')
exec(s)
rule=[(0,.60,.75),(0,.82,.95),(0,1.,1.),(1,.14,.38),(1,.54,.73),(2,.48,.71),(2,.80,.92),(2,.94,.994),(3,.818,.856),(3,1.,1.)]
tag=sys.argv[1];stab=float(sys.argv[2]);margin=float(sys.argv[3]);src=str(where/'ref-m1640.npy')
for i,n in enumerate([285,720,1536]):
    dest=str(where/f'{tag}-{i}')
    run(src,dest,n,.04,9 if i==0 else 5,[2,10])
    src=dest+'.npy'
