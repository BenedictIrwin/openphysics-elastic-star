from extend import *
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
folder=root.parent/'candidates'
def improve(src,tag,n,m,tol,iters):
    x=from_c(np.load(folder/f'{src}.npy'))[1:]
    m0=len(x)
    dw=U[1:]*weights
    lam=0.18
    def metrics(x):
        c=np.r_[1.,x]@U
        h,s=model(c,n,m)
        return np.r_[h[0],h[1]-.0004,h[3]-.0001,(s[:,:13]-tol).ravel(),s[:,13]+1e-8]
    def merit(v):
        return v[0]+lam*min(0.,min(v[1:]))
    trust=.018
    I=np.eye(m0)
    best=0
    for it in range(iters):
        f=metrics(x); merit0=merit(f); c=np.r_[1.,x]@U*weights
        J=np.array([(metrics(x+v*3e-6)-metrics(x-v*3e-6))/6e-6 for v in I]).T
        # Scale the step by its effect on the angular spectra; changing coefficients
        # with nearly indistinguishable stresses can otherwise overwhelm the linearization.
        mat=np.r_[J[1:]/np.sqrt(m),dw.T/1000,I/100.]
        _,S,V=np.linalg.svd(mat,full_matrices=False)
        B=V.T/S
        A=J@B; Co=dw.T@B
        # Omit inequalities safely away from the step's reachable linearized range.
        ii=np.where(f[1:] < trust*np.abs(A[1:]).sum(1)+.025)[0]+1
        ns=len(c); L=len(ii)
        G=np.r_[np.c_[-A[ii],-np.ones(L),np.zeros((L,ns))],np.c_[Co,np.zeros(ns),-np.eye(ns)],np.c_[-Co,np.zeros(ns),-np.eye(ns)],np.r_[np.zeros(m0+1),np.ones(ns)][None,:]]
        rhs=np.r_[f[ii],-c,c,999.5]
        res=linprog(np.r_[-A[0],lam,np.full(ns,1e-12)],A_ub=csr_matrix(G),b_ub=rhs,bounds=[(-trust,trust)]*m0+[(0,None)]+[(0,None)]*ns,method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        if not res.success:break
        step=B@res.x[:m0]
        factor=1
        for _ in range(12):
            trial=x+factor*step
            ft=metrics(trial)
            gain=merit(ft)-merit0
            if gain>2e-13:break
            factor/=2
        if gain>2e-13:x=trial
        if factor<.15:trust=max(1e-5,trust*.72)
        elif factor>=.99:trust=min(.12,trust*1.35)
        if it%15==0:
            v=metrics(x); high,ds=model(np.r_[1.,x]@U,max(190,n),max(361,m))
            ok=ds[:,:13].min()
            print(it,round(v[0],9),round(high[0],9),round(high[1],7),round(ok,7), round(trust,6),round(abs((np.r_[1.,x]@U)*weights).sum(),2),flush=True)
            np.save(folder/f'{tag}.npy',np.r_[1.,x]@U)
            save(np.r_[1.,x]@U,folder/f'{tag}.json')
            if ok > -1e-8 and high[1]>.00011 and high[0]>best:
                best=high[0]
                np.save(folder/f'{tag}-ok.npy',np.r_[1.,x]@U)
                save(np.r_[1.,x]@U,folder/f'{tag}-ok.json')
        if gain<2e-12 and trust<1e-4:break
    c=np.r_[1.,x]@U
    np.save(folder/f'{tag}.npy',c);save(c,folder/f'{tag}.json')
if __name__=='__main__':
    improve(*sys.argv[1:3],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]))
