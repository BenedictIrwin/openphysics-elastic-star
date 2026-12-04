import numpy as np
from pathlib import Path
import itertools,ctypes,json
from functools import lru_cache
from scipy.optimize import minimize
root=Path(__file__).resolve().parent
P=[p for p in itertools.combinations_with_replacement(range(7),3) if sum(p)<=6]
P.sort(key=lambda p:(sum(p),p))
keys=[(i,j) for i in range(7) for j in range(7-i)]
base=np.zeros((len(P),len(keys),14))
for row,p in zip(base,P):
    for i,j,k in set(itertools.permutations(p)):
        z=j+k
        a=2*i-1
        b=2*j-1
        e=(2*z-4*i)/3
        row[keys.index((i,z)),:7]+=[1,a,b,2*i*a,e*a,2*i*(b-a),e*(b-a)]
        for l,ii,jj,f in [(7,i-1,z,i),(8,i,z-1,j),(9,i-2,z,i*(i-1)),(10,i-1,z-1,i*j),(11,i,z-2,j*(j-1)),(12,i,z-2,j*k)]:
            if f:row[keys.index((ii,jj)),l]+=f
    G={k:v for k,v in zip(keys,row[:,7]-row[:,8]) if v}
    while G:
        i,j=max(G);f=G.pop((i,j))
        assert i>0
        row[keys.index((i-1,j)),13]+=f
        k=i-1,j+1
        G[k]=G.get(k,0)+f
        if G[k]==0:del G[k]
weights=base[:,:,0].sum(1)
lib=ctypes.CDLL(str(root/'fast.so'))
ptr=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
lib.model.argtypes=[ptr,ctypes.c_int,ctypes.c_int,ptr]
def model(c,n=54,m=16):
    A=c@base.reshape(len(P),-1)/(c@weights)
    out=np.zeros(4+14*m)
    err=lib.model(A,n,m,out)
    return (out[:4],out[4:].reshape(m,14)) if err==0 else (np.array([-.5,-10.,0.,-10.]),np.full((m,14),-10.))
def save(c,path):
    terms=[dict(powers=k,coefficient=format(v,'.15f')) for k,v in zip(P,c) if abs(v)>1e-14]
    Path(path).write_text(json.dumps(dict(terms=terms),indent=2)+'\n')
def vec(**kw):
    c=np.zeros(len(P))
    for k,v in kw.items():c[P.index(tuple(map(int,k[1:])) )]=v
    return c
if __name__=='__main__':
    for b in [.1,.2,.3,.4,.5,.6,.7,.8]:
        c=vec(p000=b,p111=1.)
        print(b,model(c)[0],model(c)[1].min(0).round(3))
