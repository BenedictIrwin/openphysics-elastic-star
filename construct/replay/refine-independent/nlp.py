from refine import *
from ctypes import CFUNCTYPE,POINTER,c_double
from numpy.ctypeslib import as_array
sdp=POINTER(c_double)
cb=CFUNCTYPE(None,sdp,sdp,sdp)
hb=CFUNCTYPE(None,sdp,sdp,c_double,sdp)
ip=ctypes.CDLL(str(Path('ipwrap.so').resolve()))
ip.run.argtypes=[ctypes.c_int,ptr,ptr,ptr,ctypes.c_int,ptr,ptr,cb,hb,ctypes.c_int,ctypes.c_int]
def run(x,n,tag,nit,trust,useh,margin):
    def obs(x):
        h,g=data(np.ascontiguousarray(x),n);return np.r_[h[:3],sample(g)]
    v=obs(x); W=np.r_[(U[1:]*weights),np.zeros((1,23))].T
    J=v[:,1:];near=v[:,0]<.10
    _,sv,V=np.linalg.svd(np.r_[J[near]/np.sqrt(near.sum()),W/800,np.eye(23)/250],full_matrices=False);B=V.T/sv
    w0=(np.r_[1.,x[:-1]]@U)*weights;CW=W@B
    def eval(z):
        d=obs(x+B@z[:23]); f=d[:,0];j=d[:,1:]@B
        f[0]*=-100;j[0]*=-100
        f[1]-=.000102;f[3:]-=margin
        G=np.r_[np.c_[j,np.zeros((len(f),23))],np.c_[-CW/100,np.eye(23)],np.c_[CW/100,np.eye(23)],np.r_[np.zeros(23),-np.ones(23)][None,:]]
        a=z[23:];wc=w0+CW@z[:23]
        return np.r_[f,a-wc/100,a+wc/100,9.9999999-a.sum()],G
    z=np.r_[np.zeros(23),abs(w0)/100]
    f,G=eval(z);m=len(f)-1
    def call(xx,ff,gg):
        a,b=eval(as_array(xx,(46,)))
        as_array(ff,(m+1,))[:]=a;as_array(gg,(m+1,46))[:]=b
    def hes(xx,l,fac,res):
        z=as_array(xx,(46,)).copy(); lam=np.r_[fac,as_array(l,(m,))]
        B2=[]
        for i in range(23):
            h=5e-7
            z[i]+=h;_,a=eval(z);z[i]-=2*h;_,b=eval(z);z[i]+=h
            B2.append((lam@(a-b))[:23]/(2*h))
        hess=np.array(B2);as_array(res,(276,))[:]=((hess+hess.T)/2)[np.tril_indices(23)]
    lo=np.zeros(m);hi=np.full(m,1e19);hi[1]=0
    state=ip.run(46,z,np.r_[np.full(23,-trust),np.zeros(23)],np.r_[np.full(23,trust),np.full(23,12.)],m,lo,hi,cb(call),hb(hes),nit,int(useh))
    xx=x+B@z[:23];c=np.r_[1.,xx[:-1]]@U;h,g=model(c,480,2401)
    print('status',state,n,h[:2],g[:,:13].min(),abs(c)@weights,'feas',np.min(eval(z)[0][1:]),flush=True)
    save(c,tag+'.json');np.save(tag+'.npy',c)
    return xx
if __name__=='__main__':
    x=start(sys.argv[1]);tag=sys.argv[2];st=int(sys.argv[3]);tr=float(sys.argv[4])
    for n,exact in [(96,st),(256,st),(512,0)]:
        x=run(x,n,tag+str(n),100 if st else 320,tr,exact,6e-7 if n<400 else 3e-7)
