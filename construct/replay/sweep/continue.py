from pathlib import Path
import os,sys
here=Path(__file__).resolve().parent
os.chdir(here.parent/'refine-independent')
sys.path.insert(0,str(Path.cwd()))
from gentle import *
code=Path('gentle.py').read_text().split("if __name__=='__main__':")[0]
code=code.replace('9.9999999-a.sum()', 'budget-a.sum()').replace('lambda z:-5*fun(z[:23].tobytes())[0][0]', 'lambda z:-5*(fun(z[:23].tobytes())[0][0]+slope*(B@z[:23])[-1])').replace('-5*fun(z[:23].tobytes())[1][0]', '-5*(fun(z[:23].tobytes())[1][0]+slope*B[-1])')
exec(code)
tag=sys.argv[1];slope=float(sys.argv[2]);low=float(sys.argv[3]);x=start(sys.argv[4]);budget=low
for i,(n,b,s,it) in enumerate([(64,low,slope,110),(96,low,0.,160),(96,.5*low+5,0.,140),(128,9.9999999,0.,170),(256,9.9999999,0.,160),(512,9.9999999,0.,170)]):
    slope=s;budget=b
    x=refine(x,n,str(here/f'{tag}-{i}'),it,.38,8e-7 if n<250 else 3e-7)
