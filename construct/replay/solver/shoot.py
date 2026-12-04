from extend import *
import casadi as ca
from scipy.signal import find_peaks
folder=root.parent/'candidates'
class Function(ca.Callback):
    def __init__(self,name,f,ps,rs):
        self.f=f;self.ps=ps;self.rs=rs;ca.Callback.__init__(self)
        self.construct(name,{'enable_fd':True,'fd_method':'central','fd_options':{'h':1e-5,'h_iter':0}})
    def get_n_in(self):return 1
    def get_n_out(self):return 1
    def get_sparsity_in(self,k):return ca.Sparsity.dense(self.ps,1)
    def get_sparsity_out(self,k):return ca.Sparsity.dense(self.rs,1)
    def eval(self,arg):return [self.f(arg[0].full().ravel())]
def run(src,tag,n=85,m=181,rounds=8,margin=2e-6):
    x0=from_c(np.load(folder/f'{src}.npy'))[1:]
    keep=set()
    seeds=[]
    for rnd in range(rounds):
        def physical(x):
            h,s=model(np.r_[1.,x]@U,n,m)
            return np.r_[h[0],h[1]-.000105,(s[:,:13]-margin).ravel()]
        f=physical(x0);st=f[2:].reshape(m,13)
        for j in range(13):
            for i in [0,*find_peaks(-st[:,j])[0],m-1]:
                if st[i,j]<.025:
                    for o in [-.015,0,.015]:keep.add(2+int(np.clip(i+round(o*m),0,m-1))*13+j)
        idx=np.array([0,1,*sorted(keep)])
        def obs(x):return physical(x)[idx]
        I=np.eye(len(x0))
        J=np.stack([(obs(x0+v*5e-6)-obs(x0-v*5e-6))/1e-5 for v in I]).T
        mat=np.r_[J/np.sqrt(len(idx)),(U[1:]*weights).T/600,I/80]
        _,S,V=np.linalg.svd(mat,full_matrices=False);B=V.T/S
        z=ca.MX.sym('z',len(x0))
        fcn=Function('response',lambda y:obs(x0+B@y),len(x0),len(idx))
        y=ca.DM(x0)+ca.DM(B)@z
        a=ca.MX.sym('a',len(P))
        c=ca.DM(U.T)@ca.vertcat(1,y)
        r=fcn(z)
        g=ca.vertcat(r[1:],(a-c),(a+c),1-ca.dot(ca.DM(weights),a)/999.9999)
        s=ca.nlpsol('star','ipopt',dict(x=ca.vertcat(z,a),f=-150*r[0],g=g),{'print_time':False,'ipopt.print_level':0,'ipopt.max_iter':135,'ipopt.hessian_approximation':'limited-memory','ipopt.mu_strategy':'adaptive','ipopt.tol':3e-8,'ipopt.bound_relax_factor':1e-12,'ipopt.acceptable_tol':2e-7,'ipopt.acceptable_iter':8})
        start=list(np.zeros(len(x0)))+list(abs(np.r_[1.,x0]@U)+1e-8)
        tr=.09 if rnd==0 else .035
        ans=s(x0=start,lbg=0,ubg=np.inf,lbx=np.r_[np.full(len(x0),-tr),np.zeros(len(a.sparsity().row()))],ubx=np.r_[np.full(len(x0),tr),np.full(len(P),1000.)])
        z1=ans['x'].full().ravel()[:len(x0)];x0=x0+B@z1
        c=np.r_[1.,x0]@U;h,q=model(c,330,1001)
        print(rnd,s.stats()['return_status'],s.stats()['iter_count'],h[0],h[1],q[:,:13].min(),abs(c)@weights,flush=True)
        if h[0]<.30:break
        save(c,folder/f'{tag}.json');np.save(folder/f'{tag}.npy',c)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6]))
