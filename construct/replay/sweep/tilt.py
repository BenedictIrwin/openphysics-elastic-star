from pathlib import Path
import os,sys
here=Path(__file__).resolve().parent
os.chdir(here.parent/'refine-independent')
sys.path.insert(0,str(Path.cwd()))
from gentle import *
code=Path('gentle.py').read_text().split("if __name__=='__main__':")[0]
code=code.replace('return np.r_[h[:3],sample(g)]','h[0]+=tilt*g[round(loc*n),ch]; return np.r_[h[:3],sample(g)]')
exec(code)
tag=sys.argv[1]; tilt0=float(sys.argv[2]); loc=float(sys.argv[3]); ch=int(sys.argv[4])
x=start('face.npy')
for i,(n,t,it) in enumerate([(64,tilt0,185),(96,.1*tilt0,210),(96,0.,300),(192,0.,215),(512,0.,175)]):
    tilt=t
    x=refine(x,n,str(here/f'{tag}-{i}'),it,.65,1.e-6 if n<200 else 2e-7)
