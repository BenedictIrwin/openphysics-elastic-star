from pathlib import Path
s=Path(__file__).with_name('new_face.py').read_text()
exec(s.split('tag=sys.argv[1]')[0])
from scipy.optimize import brentq
x=start(str(where/'nfC-2.npy'))
x[-1]=brentq(lambda r:data(np.r_[x[:-1],r],800)[0][2,0],x[-1]-.001,x[-1]+.001)
stab=.00010005;margin=7e-9;n=800
sign=np.sign((np.r_[1.,x[:-1]]@U)*weights);sign[[2,10]]=0
h,g=data(x,n); _,sv,V=np.linalg.svd(np.r_[g[::20,:5,1:].reshape(-1,23)/12,W/900,np.eye(23)/5000],full_matrices=False);B=V.T/sv
f=phys(x,n,[2,10],sign);j=f[:,1:]@B
mu=np.linalg.lstsq(j[1:].T,j[0],rcond=1e-12)[0];print('coeffs',mu);print('subgrad',mu[-2:]*10/mu[-3]);print('resid',f[:,0])
