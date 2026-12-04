from search import *
import sys
from collections import Counter
def fit(c,free,n,m,margin=1e-4,iter=140):
    orig=c.copy()
    multi=all(max(P[i])<=1 for i in free) and all(max(p)<=1 or a==0 for p,a in zip(P,c))
    @lru_cache(64)
    def calc(key):
        c=orig.copy()
        c[free]=np.frombuffer(key)
        h,s=model(c,n,m)
        if multi:
            # The radial and tangential longitudinal speeds are exactly luminal.
            w=s[:,[2,3,4,7,8,9,12]]
        else:
            w=s[:,:13]
        # Compress each constraint in radius, retaining its worst sampled value.
        return np.r_[h[0],h[1]-.0001-margin,h[3]-1e-5,*w.min(axis=0)-margin]
    fo=lambda x:calc(x.tobytes())
    cons=dict(type='ineq',fun=lambda x:fo(x)[1:])
    r=minimize(lambda x:-fo(x)[0],c[free],constraints=cons,method='SLSQP',
       options=dict(maxiter=iter,ftol=2e-11,eps=2e-7),bounds=[(-200,200)]*len(free))
    ret=orig.copy();ret[free]=r.x
    return ret,r,fo(r.x)
if __name__=='__main__':
    folder=root.parent/'candidates';folder.mkdir(exist_ok=True)
    free=[P.index(p) for p in [(0,0,0),(0,0,1),(0,1,1)]]
    for i,(a,b,c) in enumerate([(0.3,.05,.05),(.3,.05,.35),(.5,.02,.8),(.6,.3,.01),(.24,.004,-.002)]):
        x,r,f=fit(vec(p000=a,p001=b,p011=c,p111=1),free,50,23,margin=1e-5)
        if f[1:].min()>-1e-6:
            save(x,folder/f'multi-{i}.json');np.save(folder/f'multi-{i}.npy',x)
        print(i,r.success,r.message,f[:3],f.min(),np.round(x[free],5),flush=True)
