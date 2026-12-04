from extend import *
from scipy.signal import find_peaks
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
folder=root.parent/'candidates'
def fix(src,tag,margin=4e-7):
    x=from_c(np.load(folder/f'{src}.npy'))[1:]
    m=1401;n=200;I=np.eye(len(x)); YY=(U[1:]*weights).T
    def full(v):
        h,s=model(np.r_[1.,v]@U,n,m)
        return np.r_[h[0],h[1]-.000110,s[:,:13].ravel()-margin]
    for it in range(10):
        f=full(x);s=f[2:].reshape(m,13);idx=[0,1]
        for j in range(13):
            for i in [0,*find_peaks(-s[:,j])[0],m-1]:
                if s[i,j]<.003:
                    idx.extend([2+ii*13+j for ii in range(max(i-2,0),min(i+3,m))])
        idx=np.unique(idx);val=f[idx]
        J=np.stack([((full(x+v*7e-6)-full(x-v*7e-6))/1.4e-5)[idx] for v in I],axis=1)
        c=(np.r_[1.,x]@U)*weights
        # Minimize the largest coefficient adjustment. Enforce the exact L1 budget using auxiliary variables.
        nd=len(x);nc=len(c);k=len(idx)-1
        G=np.r_[np.c_[-J[1:],np.zeros((k,nc+1))],np.c_[YY,-np.eye(nc),np.zeros(nc)],np.c_[-YY,-np.eye(nc),np.zeros(nc)],np.r_[np.zeros(nd),np.ones(nc),0][None,:],
          np.c_[I,np.zeros((nd,nc)),-np.ones(nd)],np.c_[-I,np.zeros((nd,nc)),-np.ones(nd)]]
        b=np.r_[val[1:],-c,c,999.99997,np.zeros(2*nd)]
        cost=np.r_[np.zeros(nd+nc),1.]
        res=linprog(cost,A_ub=csr_matrix(G),b_ub=b,bounds=[(None,None)]*nd+[(0,None)]*(nc+1),method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
        if not res.success:break
        x+=res.x[:nd]
        c=np.r_[1.,x]@U;h,s=model(c,450,1503);a=s[:,:13].min()
        print(it,src,h[0],h[1],a,abs(c)@weights,res.fun,flush=True)
        if a>1e-8 and h[1]>.0001001 and abs(c)@weights<1000:
            np.save(folder/f'{tag}.npy',c);save(c,folder/f'{tag}.json');break
if __name__=='__main__':fix(sys.argv[1],sys.argv[2],float(sys.argv[3]))
