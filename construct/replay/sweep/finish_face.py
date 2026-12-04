import os,sys
from pathlib import Path
root=Path(__file__).resolve().parent.parent
os.chdir(root/'refine-independent')
sys.path.insert(0,str(Path.cwd()))
s=Path('reduced.py').read_text().split("if __name__=='__main__':")[0]
s=s.replace('.000103,','stability,').replace('3.0e-7,','guard,')
exec(s)
stability=float(sys.argv[2]); guard=float(sys.argv[3]); tag=sys.argv[1]
source='face-ok.npy'
for n in [320,960]:
    dest=str(root/'sweep'/f'{tag}-{n}')
    run(source,dest,n,0.025,15,[4,5]);source=dest+'.npy'
