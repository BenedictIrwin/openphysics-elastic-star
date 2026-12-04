from extend import *
from scipy.signal import find_peaks
folder=root.parent/'candidates'
def sqp(src,tag,n,m,margin,loops):
    x=from_c(np.load(folder/f'{src}.npy'))[1:];nd=len(x);nc=nd+1
    I=np.eye(nd)
    old=set()
    for it in range(loops):
        def full(x):
            h,s=model(np.r_[1.,x]@U,n,m); return np.r_[h[0],h[1]-.000106,(s[:,:13]-margin).ravel()]
        f=full(x);s=f[2:].reshape(m,13)
        ix={0,1}
        for j in range(13):
            if s[:,j].min()<.05:
                for i in np.linspace(0,m-1,37).round().astype(int):
                    ix.add(2+i*13+j)
            idx=[0,*find_peaks(-s[:,j])[0],m-1]
            for i in idx:
                if s[i,j]<.01:ix.add(2+i*13+j)
        old.update(ix); ix=np.array(sorted(old))
        def fun(x):return full(x)[ix]
        def grad(x):return np.stack([(fun(x+v*8e-6)-fun(x-v*8e-6))/1.6e-5 for v in I],axis=1)
        J=grad(x);W=(U[1:]*weights).T
        _,sv,v=np.linalg.svd(np.r_[J/np.sqrt(len(J)),W/600,I/90],full_matrices=False);B=v.T/sv
        def a0(y):return ((np.r_[1.,(x+B@y[:nd])]@U)*weights)/1000
        Aw=W@B/1000
        @lru_cache(20)
        def evaluate(key):return fun(x+B@np.frombuffer(key))
        @lru_cache(20)
        def derivative(key):return grad(x+B@np.frombuffer(key))@B
        def ph(z):return evaluate(z[:nd].tobytes())
        def pj(z):return derivative(z[:nd].tobytes())
        def con(z):
            a=z[nd:];v=a0(z);return np.r_[ph(z)[1:],a-v,a+v,.99999996-a.sum()]
        def cj(z):
            A=pj(z)[1:];return np.r_[np.c_[A,np.zeros((len(A),nc))],np.c_[-Aw,np.eye(nc)],np.c_[Aw,np.eye(nc)],np.r_[np.zeros(nd),-np.ones(nc)][None,:]]
        zero=np.zeros(nd);ini=np.r_[zero,abs(a0(zero))]
        tr=.012 if it<2 else .025
        res=minimize(lambda z:-3000*ph(z)[0],ini,jac=lambda z:np.r_[-3000*pj(z)[0],np.zeros(nc)],constraints=dict(type='ineq',fun=con,jac=cj),bounds=[(-tr,tr)]*nd+[(0,1.)]*nc,
           method='SLSQP',options=dict(maxiter=120,ftol=2e-11))
        zz=x+B@res.x[:nd]
        c=np.r_[1.,zz]@U;h,s=model(c,300,1501)
        print(it,res.nit,res.message,h[:2],s[:,:13].min(),abs(c)@weights,flush=True)
        if h[0]<.389:break
        x=zz
        save(c,folder/f'{tag}.json');np.save(folder/f'{tag}.npy',c)
if __name__=='__main__':sqp(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]))
