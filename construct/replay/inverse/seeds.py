from pathlib import Path
import sys
import numpy as np
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'solver'))
from extend import *
rng=np.random.default_rng(92731)
seeds={}
for i in range(54000):
 p=rng.uniform(.13,.88);shear=rng.uniform(.005,.64);speed=rng.uniform(.65,1);q=(1+p)/2
 a=np.zeros(len(P));a[:4]=[1.,q,(speed-1)*q/4,(speed-1)*q/2+(1-shear)*q]
 # Two independent shear invariants plus third and fourth bulk derivatives.
 a[4:7]=rng.normal(size=3)*[.18,.33,.65]
 a[7:11]=rng.normal(size=4)*[.22,.25,.45,.85]
 c=a@U;h,s=model(c,43,19)
 if h[0]<.34 or h[1]<.00015 or s.min() < -.004:continue
 cell=(int(p//.10), int(shear//.13))
 val=h[0]-.03*max(0.,-s.min())
 if cell not in seeds or val>seeds[cell][0]:seeds[cell]=(val,c)
for cell,(val,c) in sorted(seeds.items(),key=lambda x:-x[1][0]):
 h,s=model(c,160,151)
 if h[0]<0:continue
 tag='virgin'+'-'.join(map(str,cell));np.save(folder/(tag+'.npy'),c)
 print(tag,h[:2],s[:,:13].min(),flush=True)
