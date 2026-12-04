from reduced import *
from scipy.linalg import null_space
def prep():
 x=start('face.npy');n=128
 h,g=data(x,n);_,s,V=np.linalg.svd(np.r_[g[::3,:5,1:].reshape(-1,23)/10,W/900,np.eye(23)/1000],full_matrices=False);B=V.T/s
 c=(np.r_[1.,x[:-1]]@U)*weights;sign=np.sign(c); holes=[4,5];sign[holes]=0
 def dat(x):
    f=phys(x,n,holes,sign);return f[:,0],f[:,1:]@B
 f,j=dat(x);nu=null_space(j[1:]); coeff=np.r_[1,-np.linalg.lstsq(j[1:].T,j[0],rcond=None)[0]]
 A=[]
 for d in nu.T:
    eps=2e-6
    jm=dat(x-B@d*eps)[1];jp=dat(x+B@d*eps)[1];A.append(coeff@(jp-jm)@nu/(2*eps))
 A=np.array(A);vs,ev=np.linalg.eigh(-(A+A.T)/2)
 return x,B,sign,dat,vs,nu@ev
if __name__=='__main__':
 x,B,sign,dat,e,r=prep();print(e)
