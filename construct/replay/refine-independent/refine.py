from ad import *
from functools import lru_cache
from scipy.optimize import minimize
from scipy.signal import find_peaks
import sys
def sample(g):
    n=len(g)-1
    planes=[]
    for j in range(5):
        v=g[:,j]
        # Each window follows its least-admissible radius as the material changes.
        for l,r in zip(np.linspace(0,n,13).astype(int)[:-1],np.linspace(0,n,13).astype(int)[1:]):
            k=np.argmin(v[l:r+1,0])+l
            mid=np.clip(k,1,n-1);s0,s1,s2=v[mid-1:mid+2]
            f0,f1,f2=s0[0],s1[0],s2[0];den=f0+f2-2*f1
            if den>0:
                a=np.clip(.5*(f0-f2)/den,max(l-mid,-1),min(r-mid,1))
                yy=s1+a/2*(s2-s0)+a*a/2*(s2+s0-2*s1)
                if yy[0]<v[k,0]:planes.append(yy);continue
            planes.append(v[k])
    return np.array(planes)

def refine(x,n,tag,iterations,trust=.075,margin=1e-6):
    def obs(x):
        h,g=data(np.ascontiguousarray(x),n); return np.r_[h[:3],sample(g)]
    v=obs(x)
    # Keep variables in directions distinguished by the active elastic and stellar responses.
    W=np.r_[(U[1:]*weights),np.zeros((1,23))].T
    from scipy.linalg import svd
    J=v[:,1:];near=v[:,0]<.15
    _,s,V=svd(np.r_[J[near]/np.sqrt(near.sum()),W/1100,np.eye(23)/650],full_matrices=False)
    B=V.T/s
    w0=(np.r_[1.,x[:-1]]@U)*weights
    CW=W@B
    @lru_cache(8)
    def fun(key):
        z=x+B@np.frombuffer(key);d=obs(z)
        return d[:,0],d[:,1:]@B
    def mats(z):
        F,G=fun(z[:23].tobytes()); sc=w0+CW@z[:23];a=z[23:]
        val=np.r_[F[1]-.0001015,F[3:]-margin,a-sc/100,a+sc/100,9.9999999-a.sum()]
        A=np.r_[np.c_[G[1],np.zeros(23)].ravel()[None,:] if False else np.r_[G[1],np.zeros(23)][None,:],np.c_[G[3:],np.zeros((len(F)-3,23))],np.c_[-CW/100,np.eye(23)],np.c_[CW/100,np.eye(23)],np.r_[np.zeros(23),-np.ones(23)][None,:]]
        return val,A
    ini=np.r_[np.zeros(23),abs(w0)/100]
    eq=dict(type='eq',fun=lambda z:fun(z[:23].tobytes())[0][2],jac=lambda z:np.r_[fun(z[:23].tobytes())[1][2],np.zeros(23)])
    cons=dict(type='ineq',fun=lambda z:mats(z)[0],jac=lambda z:mats(z)[1])
    res=minimize(lambda z:-10000*fun(z[:23].tobytes())[0][0],ini,jac=lambda z:np.r_[-10000*fun(z[:23].tobytes())[1][0],np.zeros(23)],
                 constraints=[eq,cons],bounds=[(-trust,trust)]*23+[(0,10)]*23,method='SLSQP',options=dict(ftol=3e-12,maxiter=iterations))
    xx=x+B@res.x[:23];c=np.r_[1.,xx[:-1]]@U
    h,s=model(c,500,2301);mn=s[:,:13].min()
    print(n,res.nit,res.message,fun(res.x[:23].tobytes())[0][:3],h[:2],mn,abs(c)@weights,flush=True)
    np.save(tag+'.npy',c);save(c,tag+'.json')
    return xx
if __name__=='__main__':
    x=start(sys.argv[1]);tag=sys.argv[2];tr=float(sys.argv[3]);it=int(sys.argv[4])
    for n in [128,256,512,640]:
        x=refine(x,n,tag+str(n),it,tr,3e-7 if n<500 else 1.4e-7)
