from reduced import *
from scipy.signal import find_peaks
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

def jets(x,n,choose=None):
    h,g=data(np.ascontiguousarray(x),n)
    # The upper-eigenvalue response coincides exactly with a diagonal where its coupling has the inactive sign.
    if choose is None:
        desc=[(-3,0,0),(-2,0,0),(-1,0,0)]
        for j in range(5):
            v=g[:,j,0];idx=np.r_[0,find_peaks(-v)[0],n]
            for z in idx:
                if v[z]>.1:continue
                if j>2 and v[z]>min(g[z,1,0],g[z,2,0])-1e-9: continue
                # No duplicate rows at center. Both longitudinal speeds have the same value there.
                if z==0 and j==2:continue
                l,r=max(0,z-3),min(n,z+3)
                desc.append((j,l/n,r/n))
    else:desc=choose
    f=[]
    for j,l,r in desc:
        if j==-3: f.append(h[0]);continue
        if j==-2: f.append(h[2]);continue
        if j==-1: f.append(h[1]-np.r_[.000103,np.zeros(23)]);continue
        f.append(minjet(g[:,j,:],l,r)-np.r_[5e-7,np.zeros(23)])
    return np.array(f),desc

def run(x,tag,n,loops,trust):
    x0=x.copy();best=0;lastvalid=0
    for it in range(loops):
        h,g=data(np.ascontiguousarray(x),n)
        f,desc=jets(x,n)
        Wmat=np.r_[g[::max(n//48,1),:5,1:].reshape(-1,23)/20,W/800,np.eye(23)/1000]
        _,s,V=np.linalg.svd(Wmat,full_matrices=False);B=V.T/s
        v=f[:,0];J=f[:,1:]@B
        cw=(np.r_[1.,x[:-1]]@U)*weights;cw0=cw
        D=W@B; eps=4e-7
        # Model active acoustic minima at their current radii; inertia positivity and energy are distant here.
        def lp(v,J,D,cw,tr,restore=False):
            ne=len(v)-2;nn=23
            A=np.r_[np.c_[-J[2:],np.zeros((ne,23)),np.full(ne,-1.)],np.c_[D,-np.eye(23),np.zeros(23)],np.c_[-D,-np.eye(23),np.zeros(23)],np.r_[np.zeros(23),np.ones(23),0][None,:]]
            b=np.r_[v[2:],-cw,cw,999.99997]
            cost=np.r_[(-1000*J[0] if not restore else np.zeros(23)),np.zeros(23),5000]
            return linprog(cost,A_ub=csr_matrix(A),b_ub=b,A_eq=np.r_[J[1],np.zeros(24)][None,:],b_eq=[-v[1]],bounds=[(-tr,tr)]*23+[(0,None)]*24,method='highs',options=dict(dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9))
        sol=lp(v,J,D,cw,trust)
        if not sol.success:
            trust*=1.5
            if trust>1:break
            continue
        mu=-sol.ineqlin.marginals[:len(v)-2];active=[desc[1]]+[desc[i+2] for i,w in enumerate(mu) if w>1e-7]
        step=sol.x[:23]; proposed=cw+D@step
        zeros=np.where(abs(proposed)<2e-8)[0]
        sign=np.sign(proposed);sign[zeros]=0
        # Nonlinear face retraction. Follow the actual extremum throughout its local basin.
        keep=[]
        for j,l,r in active:
            if j>=0:
                a=(l+r)/2;l=max(0,a-.035);r=min(1,a+.035)
            keep.append((j,l,r))
        cap=abs(proposed).sum()>999.995
        def normals(y):
            z,_=jets(y,n,keep); d=z[:,0];G=z[:,1:]@B
            c=(np.r_[1.,y[:-1]]@U)*weights
            if cap:d=np.r_[d,(c@sign-999.99997)/100];G=np.r_[G,(sign@D/100)[None,:]]
            if len(zeros):d=np.r_[d,c[zeros]/100];G=np.r_[G,D[zeros]/100]
            return d,G
        alpha=1;tick=0
        old_vi=max(0,-v[2:].min(),abs(v[1]))
        for trial in range(9):
            y=x+B@(alpha*step)
            for k in range(6):
                d,G=normals(y)
                if abs(d).max()<1e-9:break
                p=np.linalg.lstsq(G,-d,rcond=1e-9)[0]
                if np.linalg.norm(p)>trust*4:break
                y+=B@p
            z,new=jets(y,n);val=z[:,0]
            c=np.r_[1.,y[:-1]]@U
            worst=max(0,-val[2:].min(),abs(val[1]),(abs(c)@weights-1000)/3000)
            gain=val[0]-v[0]
            if np.isfinite(worst+gain) and (gain-2*worst>0 or (old_vi>2e-7 and worst<.7*old_vi and gain>-.01)):
                x=y;tick=1
                trust=min(.14,trust*1.34) if alpha>.7 else max(.00008,trust*.82)
                break
            alpha*=.5
        if not tick:trust*=.65
        if it%3==0:
            c=np.r_[1.,x[:-1]]@U;H,F=model(c,430,2001);mn=F[:,:13].min()
            print(tag,it,H[0],H[1],mn,trust,len(keep),cap,zeros,flush=True)
            if H[0]>best and H[1]>.000101 and mn>-5e-8 and abs(c)@weights<1000:
                best=H[0];np.save(tag+'-ok.npy',c);save(c,tag+'-ok.json')
        if trust<2e-6:break
    c=np.r_[1.,x[:-1]]@U;np.save(tag+'.npy',c);save(c,tag+'.json')
if __name__=='__main__':
    run(start(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]))
