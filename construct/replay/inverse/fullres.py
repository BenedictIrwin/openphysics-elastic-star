from pathlib import Path
s=Path(__file__).with_name('new_face.py').read_text()
exec(s.split('tag=sys.argv[1]')[0])
from scipy.optimize import brentq
tag=sys.argv[1];stab=float(sys.argv[2]);margin=float(sys.argv[3])
x=start(str(where/'nfA-2.npy'))
x[-1]=brentq(lambda r:data(np.r_[x[:-1],r],500)[0][2,0],x[-1]-.001,x[-1]+.001)
sign=np.sign((np.r_[1.,x[:-1]]@U)*weights);sign[[2,10]]=0
for n in (1700,3500,5500):
 h,g=data(x,n)
 _,sv,V=np.linalg.svd(np.r_[g[::n//55,:5,1:].reshape(-1,23)/12,W/900,np.eye(23)/5000],full_matrices=False)
 B=V.T/sv
 for k in range(10):
    f=phys(x,n,[2,10],sign);j=f[1:,1:]@B
    if max(abs(f[1:,0]))<2e-13:break
    dx=B@np.linalg.lstsq(j,-f[1:,0],rcond=1e-12)[0]
    x+=dx
 print(n,k,f[0,0],max(abs(f[1:,0])),flush=True)
 c=np.r_[1.,x[:-1]]@U
 np.save(where/f'{tag}-{n}.npy',c);save(c,where/f'{tag}-{n}.json')
