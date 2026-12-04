from optim import *
from math import comb,prod
M=len(P)
# P[0] fixes the central normalization, and every other shifted monomial vanishes there.
U=np.zeros((M,M))
for i,pattern in enumerate(P):
    for powers in set(itertools.permutations(pattern)):
        for t in itertools.product(*(range(a+1) for a in powers)):
            if t!=tuple(sorted(t)):continue
            U[i,P.index(t)]+=prod(comb(a,b) for a,b in zip(powers,t))*(-1)**(sum(powers)-sum(t))
def refine(x,mask,n=65,m=28,margin=1e-5,iterations=150):
    free=np.flatnonzero(mask); base=x.copy()
    @lru_cache(128)
    def run(key):
        z=base.copy();z[free]=np.frombuffer(key)
        c=z@U
        h,s=model(c,n,m)
        # The tangential pressure is allowed to vanish at the surface.
        return np.r_[h[0],h[1]-.0001-10*margin,h[3]-.0001,950.-(abs(c)@weights),s[:,:13].min(0)-margin, s[:,13].min()+1e-8]
    ev=lambda x:run(x.tobytes())
    r=minimize(lambda x:-ev(x)[0],x[free],constraints=dict(type='ineq',fun=lambda x:ev(x)[1:]),
          method='SLSQP',bounds=[(-30,30)]*len(free),options=dict(maxiter=iterations,ftol=2e-10,eps=5e-8))
    base[free]=r.x
    return base,r,ev(r.x)
def from_c(c):return np.linalg.solve(U.T,c/(c@weights))
def go(start,tag,stages):
    folder=root.parent/'candidates'
    x=from_c(np.load(folder/start))
    for label,mask,n,m,margin,it in stages:
        y,r,f=refine(x,mask,n,m,margin,it)
        test=model(y@U,max(160,n),max(121,m))
        a3=test[1][:,:13].min()
        print(tag,label,r.nit,r.message,f[0],f[1:].min(),test[0][:2],a3,flush=True)
        if f[0]>0 and f[1:].min()>-.003:
            x=y
            np.save(folder/f'{tag}-{label}.npy',x@U)
            save(x@U,folder/f'{tag}-{label}.json')
def mask(k):return np.array([0<sum(p)<=k for p in P])
if __name__=='__main__':
    tag=sys.argv[1]; start=sys.argv[2] if len(sys.argv)>2 else 'multi-2.npy'
    stages=[(f'd{k}',mask(k),64,33,.0001,200) for k in range(2,7)]
    go(start,tag,stages)
