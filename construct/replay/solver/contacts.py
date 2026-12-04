from extend import *
from scipy.signal import find_peaks
folder=root.parent/'candidates'
def optimize(src,tag,n=110,m=281,margin=2e-6,rounds=12):
    x=from_c(np.load(folder/f'{src}.npy'))[1:]
    J0=np.eye(len(x)); trust=.020
    old=set()
    for iteration in range(rounds):
        def full(x):
            c=np.r_[1.,x]@U
            h,s=model(c,n,m)
            return np.r_[h[0],h[1]-.000116,s.ravel()]
        f=full(x)
        s=f[2:].reshape(m,14)
        selected={0,1}
        for j in range(14):
            minima=[0,*find_peaks(-s[:,j])[0],m-1]
            for i in minima:
                if s[i,j]<.04:
                    for frac in (0.,-.006,.006):
                        loc=min(m-1,max(0,i+round(frac*m)))
                        selected.add(2+loc*14+j)
        old.update(selected)
        ix=np.array(sorted(old))
        def physics(x):
            f=full(x)[ix]
            f[2:]-=margin
            return f
        j=np.array([(physics(x+v*1e-5)-physics(x-v*1e-5))/2e-5 for v in J0]).T
        # Normalize by response sensitivity so the nearly redundant polynomial
        # directions can also move to their optimal coefficients.
        mat=np.r_[j/np.sqrt(len(ix)),(U[1:]*weights).T/1100,J0/300]
        _,ss,V=np.linalg.svd(mat,full_matrices=False);B=V.T/ss
        @lru_cache(40)
        def data(key):
            y=np.frombuffer(key); c=np.r_[1.,x+B@y]@U
            return np.r_[physics(x+B@y), (999.9995-np.sqrt((weights*c)**2+1e-11).sum())/200]
        ev=lambda y:data(y.tobytes())
        cons=dict(type='ineq',fun=lambda y:ev(y)[1:])
        r=minimize(lambda y:-100*ev(y)[0],np.zeros(len(x)),jac='3-point',method='SLSQP',constraints=cons,bounds=[(-trust,trust)]*len(x),
            options=dict(maxiter=60,ftol=2e-10,finite_diff_rel_step=1e-4))
        step=B@r.x
        # Recheck all radii before accepting a new active set.
        y=x+step
        h,g=model(np.r_[1.,y]@U,max(220,n),max(1501,m));mn=g[:,:13].min()
        print(iteration,r.nit,r.message,h[0],h[1],mn,abs((np.r_[1.,y]@U)*weights).sum(),len(ix),flush=True)
        if h[0]>0 and mn>-.002 and h[1]>-.01:
            x=y
            c=np.r_[1.,x]@U
            np.save(folder/f'{tag}.npy',c);save(c,folder/f'{tag}.json')
            if mn>0 and h[1]>.000101:
                np.save(folder/f'{tag}-ok.npy',c);save(c,folder/f'{tag}-ok.json')
        trust=(min(.06,trust*1.2) if mn>-2e-5 else max(.001,trust*.70))
if __name__=='__main__':
    optimize(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]))
