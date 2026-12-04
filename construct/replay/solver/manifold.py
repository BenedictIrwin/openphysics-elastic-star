"""Sequential linearization followed by feasibility restoration along the trial step."""
from extend import *
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
folder=root.parent/'candidates'
def run(src,tag,n,m,initial,rounds):
    x=from_c(np.load(folder/f'{src}.npy'))[1:]; nd=len(x);nc=len(P);Id=np.eye(nd);W=(U[1:]*weights).T
    margin=8e-7
    def evaluate(x):
        h,s=model(np.r_[1.,x]@U,n,m)
        return np.r_[h[0],h[1]-.000106,(s[:,:13]-margin).ravel()]
    def jac(x):
        return np.stack([(evaluate(x+h*8e-6)-evaluate(x-h*8e-6))/1.6e-5 for h in Id],axis=1)
    def step(x,J,f,trust,restore=False):
        c=(np.r_[1.,x]@U)*weights
        # Whiten directions by observables across the *whole* star.
        _,sv,V=np.linalg.svd(np.r_[J/np.sqrt(m), W/300, Id/30],full_matrices=False)
        B=V.T/sv; A=J@B;CO=W@B
        mask=np.where(f[1:]<3*trust*np.sum(abs(A[1:]),1)+3e-4)[0]+1; ln=len(mask)
        G=np.r_[np.c_[-A[mask],np.zeros((ln,nc+1))],np.c_[CO,-np.eye(nc),np.zeros(nc)],np.c_[-CO,-np.eye(nc),np.zeros(nc)],np.r_[np.zeros(nd),np.ones(nc),0][None,:],np.c_[Id,np.zeros((nd,nc)),-np.ones(nd)],np.c_[-Id,np.zeros((nd,nc)),-np.ones(nd)]]
        rhs=np.r_[f[mask],-c,c,999.99997,np.zeros(2*nd)]
        if restore:
            cost=np.r_[np.zeros(nd+nc),1.]
        else:
            cost=np.r_[-A[0], np.zeros(nc),1e-9]
        r=linprog(cost,A_ub=csr_matrix(G),b_ub=rhs,bounds=[(-trust,trust)]*nd+[(0,None)]*nc+[(0,trust)],method='highs',options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
        return B@r.x[:nd] if r.success else None
    f=evaluate(x);trust=initial;best=0.
    for i in range(rounds):
        J=jac(x)
        if np.min(f[1:])< -1e-7:
            d=step(x,J,f,max(trust,1e-4),True)
            if d is None:break
            x+=d;f=evaluate(x);continue
        d=step(x,J,f,trust)
        if d is None:trust*=.6;continue
        y=x+d;v=evaluate(y)
        for j in range(4):
            if min(v[1:])>-1e-8:break
            correction=step(y,jac(y),v,max(trust,1e-5),True)
            if correction is None:break
            y+=correction;v=evaluate(y)
        gain=v[0]-f[0];pred=J[0]@d
        if min(v[1:])>=-1e-8 and gain>-1e-12 and abs((np.r_[1.,y]@U)*weights).sum()<=1000:
            x=y;f=v
            if gain>.6*pred: trust=min(.07,trust*1.45)
            elif gain<.15*pred:trust*=.7
        else:trust*=.55
        c=np.r_[1.,x]@U
        if i%4==0:
            h,s=model(c,450,2401)
            print(i,f[0],h[0],h[1],s[:,:13].min(),trust,flush=True)
            np.save(folder/f'{tag}.npy',c);save(c,folder/f'{tag}.json')
            if h[0]>best and h[1]>.000101 and s[:,:13].min()>1e-8:
                best=h[0];np.save(folder/f'{tag}-ok.npy',c);save(c,folder/f'{tag}-ok.json')
        if trust<2e-7:break
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]))
