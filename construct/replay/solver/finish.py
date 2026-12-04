from extend import *
from scipy.signal import find_peaks
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
folder=root.parent/'candidates'
def run(src,tag,iterations=18,goal=4e-7):
    xx=from_c(np.load(folder/f'{src}.npy'))[1:];basis=np.eye(len(xx));n=190;m=1001
    best=0
    YY=(U[1:]*weights).T
    for it in range(iterations):
        def full(x):
            c=np.r_[1.,x]@U
            h,s=model(c,n,m)
            return np.r_[h[0],h[1]-.000108,(s[:,:13]-goal).ravel()]
        f=full(xx);s=f[2:].reshape(m,13)
        group=[]
        for j in range(13):
            minima=[0,*find_peaks(-s[:,j])[0],m-1]
            for i in minima:
                if s[i,j]<.03:
                    group += [2+k*13+j for k in range(max(0,i-2),min(m,i+3))]
        idx=np.unique([0,1,*group]); vals=f[idx]
        J=np.stack([((full(xx+v*1e-5)-full(xx-v*1e-5))/2e-5)[idx] for v in basis],axis=1)
        mat=np.r_[J/np.sqrt(len(idx)),YY/950,basis/100]
        _,sig,vt=np.linalg.svd(mat,full_matrices=False)
        B=vt.T/sig
        jc=YY@B; jj=J@B
        nc=len(P);nd=len(xx);c=(np.r_[1.,xx]@U)*weights
        trust=.00035 if it<4 else .0009
        G=np.r_[np.c_[-jj[1:],np.zeros((len(idx)-1,nc))],np.c_[jc,-np.eye(nc)],np.c_[-jc,-np.eye(nc)],np.r_[np.zeros(nd),np.ones(nc)][None,:]]
        b=np.r_[vals[1:],-c,c,999.99995]
        res=linprog(np.r_[-jj[0],np.full(nc,1e-13)],A_ub=csr_matrix(G),b_ub=b,bounds=[(-trust,trust)]*nd+[(0,None)]*nc, method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not res.success:
            print(res.message); break
        xx+=B@res.x[:nd]
        c=np.r_[1.,xx]@U
        h,s=model(c,420,1901)
        mn=s[:,:13].min()
        print(it,h[0],h[1],mn,abs(c)@weights,flush=True)
        if mn>=0. and h[1]>.000101 and abs(c)@weights<1000 and h[0]>best:
            best=h[0]; np.save(folder/f'{tag}-ok.npy',c);save(c,folder/f'{tag}-ok.json')
    np.save(folder/f'{tag}.npy',c);save(c,folder/f'{tag}.json')
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]))
