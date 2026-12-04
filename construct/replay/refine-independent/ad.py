from pathlib import Path
import sys,ctypes,numpy as np
from math import comb
sys.path.append(str(Path('../solver').resolve()))
from extend import U,base,keys,from_c,model,weights,save,P
# Centered material-coordinate powers avoid cancellation in a 1000-condition-number EOS.
L=np.zeros((28,28))
for ii,(i,j) in enumerate(keys):
 for jj,(u,v) in enumerate(keys):
    if i>=u and j>=v:L[ii,jj]=comb(i,u)*comb(j,v)
B=np.einsum('pq,qkj,ki->ijp',U,base,L).copy()
B[np.abs(B)<1e-9]=0
ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib=ctypes.CDLL(str(Path('physics.so').resolve()))
lib.integrate.argtypes=[ptr,ptr,ctypes.c_int,ptr]
def data(x,n):
    y=np.empty((4+8*(n+1),24))
    lib.integrate(x,B,n,y)
    return y[:4],y[4:].reshape(n+1,8,24)
def start(src):
    c=np.load(src); r=model(c,160,50)[0][2]
    return np.r_[from_c(c)[1:],r]
if __name__=='__main__':
 x=start('../candidates/fixed2.npy')
 for n in [32,64,128,256,512]:
    h,g=data(x,n)
    print(n,h[:,0],g[:,:,0].min(0))
 from time import perf_counter
 t=perf_counter()
 for _ in range(20):data(x,128)
 print('time',(perf_counter()-t)/20)
 v=np.random.default_rng(20).normal(size=len(x));v[-1]=.01
 a,b=data(x,128);lo,lb=data(x-1e-6*v,128);hi,hb=data(x+1e-6*v,128)
 print('sens',np.c_[a[:,1:]@v,(hi[:,0]-lo[:,0])/2e-6]);print('max grad b err',np.abs(b[:,:,1:]@v-(hb[:,:,0]-lb[:,:,0])/2e-6).max())
