from extend import *
import casadi as ca
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
def physics():
    x=ca.SX.sym('x',M-1)
    c=ca.mtimes(ca.DM(U.T),ca.vertcat(1,x))
    co=ca.mtimes(ca.DM(base.reshape(M,-1).T),c)
    y=ca.SX.sym('y',6);r=ca.SX.sym('r')
    d,h,mu,phi,z,traction=ca.vertsplit(y)
    v=h**(2/3);u=(d/v)**2
    powers=ca.vertcat(*[u**i*v**j for i,j in keys])
    f=ca.reshape(co,14,len(keys))@powers
    R,p,pt,D,E,qd,qh,f1,f2,f11,f12,f22,f23,G=ca.vertsplit(f)
    sg=ca.sqrt(1-2*r*r*mu);H=R+p;q=pt-p
    dh=-3*(h-d/sg)/r; ph=r*(mu+p)/sg**2
    dp=2*q/r-H*ph; dd=d/D*(dp-E*dh/h)
    red=ca.exp(3*phi)/sg
    W=4*((qd-q)/r)**2+D*((2*q-6*qh)/r**2-4*dp/r+(6*q/r-dp)*ph-2*H*p/sg**2)
    rhs=ca.vertcat(dd,dh,(R-3*mu)/r,ph,(-3*(1+E/D)*z+traction/(red*D))/r,3*E*traction/(r*D)-red*r*W*z/D)
    rr=1+2*u*f11/f1;tt=1+2*v*f22/f2;rt=1+v*G/f1;tr=1+u*G/f2;sh=1+v*(f22-f23)/f2
    k=u*v*(2*f12+G)**2/(f1*f2)
    def det(a,b,c,d):
        A=(c-a)*(d-b)+k;B=a*(d-b)+b*(c-a)-k
        t=ca.fmin(1.,ca.fmax(0.,-B/(2*ca.fmax(A,1e-10))))
        return (a+(c-a)*t)*(b+(d-b)*t)-k*t*(1-t)
    speeds=ca.vertcat(rr,tt,rt,tr,sh)
    feats=ca.vertcat(speeds,1-speeds,det(rt,tt,rr,tr),det(1-rt,1-tt,1-rr,1-tr),R-pt,pt)
    return ca.Function('rhs',[x,r,y],[rhs]),ca.Function('data',[x,y],[feats,p,3*(D+E)])
def initial(x,R,nodes,data,rhs):
    ys=np.array([1.,1.,1/3,0.,1.,1.])
    ys[-1]=float(data(x,ys)[2])
    # Start the integration off the regular singular point with data from the
    # official equations, then interpolate solely to initialize the nonlinear solve.
    mat=(np.r_[1.,x]@U)@base.reshape(M,-1)
    R0,p,pt,D,E=mat.reshape(-1,14).sum(axis=0)[:5]
    d2=-((R0+p)*(R0/3+p)+R0*E)/(2*D);h2=(3*d2+R0)/5
    small=2e-4
    init=ys+small**2*np.array([d2,h2,(R0+p)*d2/5,(R0/3+p)/2,0.,0.])
    grid=R*nodes
    sol=solve_ivp(lambda t,y:rhs(x,t,y).full().ravel(),[small,R],init,t_eval=grid[1:],rtol=3e-8,atol=2e-9)
    assert len(sol.t)==len(nodes)-1
    return np.c_[ys,sol.y]
def run(src,tag,N,slack,limit,cap=995):
    folder=root.parent/'candidates'
    c=np.load(folder/f'{src}.npy');x0=from_c(c)[1:];r0=model(c,160,60)[0][2]
    rhs,data=physics()
    from scipy.signal import find_peaks
    H,features=model(c,410,1201)
    pts=list(np.linspace(0.,1.,N+1))
    # Put mesh nodes at each binding acoustic extremum on the previous continuous profile.
    for j in (4,5,6,10,11,12):
        for i in find_peaks(-features[:,j])[0]:
            if features[i,j]<.002:
                a=i/1200
                if min(abs(a-np.array(pts)))>.001:pts.append(a)
    nodes=np.sort(pts);N=len(nodes)-1
    Y0=initial(x0,r0,nodes,data,rhs)
    opt=ca.Opti()
    x=opt.variable(M-1);R=opt.variable();Y=opt.variable(6,N+1)
    # Auxiliary bounds implement the normalization-dependent coefficient budget exactly.
    a=opt.variable(M)
    cc=ca.DM(U.T)@ca.vertcat(1,x)
    opt.subject_to(a>=cc);opt.subject_to(a>=-cc);opt.subject_to(ca.dot(ca.DM(weights),a)<=cap)
    opt.subject_to(opt.bounded(.65,R,2.5))
    rr=R*ca.DM(nodes)
    def impose(y,fac=1):
        g,p,_=data(x,y)
        opt.subject_to(g[:-1]>=slack*fac)
        opt.subject_to(g[-1]>=0)
        opt.subject_to(y[4]>=.0002)
    _,pc,chi=data(x,Y[:,0])
    opt.subject_to(Y[:,0]==ca.vertcat(1.,1.,1/3,0.,1.,chi))
    fs=[ca.DM.zeros(6,1)]+[rhs(x,rr[i],Y[:,i]) for i in range(1,N+1)]
    for i in range(N):
        rv=rr[i+1]-rr[i]
        ym=(Y[:,i]+Y[:,i+1])/2+rv*(fs[i]-fs[i+1])/8
        fm=rhs(x,(rr[i]+rr[i+1])/2,ym)
        opt.subject_to(Y[:,i+1]-Y[:,i]==rv*(fs[i]+4*fm+fs[i+1])/6)
        impose(Y[:,i]);impose(ym)
    impose(Y[:,-1])
    opt.subject_to(data(x,Y[:,-1])[1]==0)
    opt.subject_to(Y[5,-1]>=(.000105+slack)*chi*Y[4,-1])
    opt.minimize(-(R**2*Y[2,-1]))
    opt.set_initial(x,x0);opt.set_initial(R,r0);opt.set_initial(Y,Y0)
    opt.set_initial(a,np.abs(c)+.01)
    opt.solver('ipopt',{'expand':False,'print_time':False},{'print_level':2,'max_iter':limit,'tol':1e-8,'acceptable_tol':2e-7,'acceptable_iter':12,'mu_strategy':'adaptive','bound_relax_factor':1e-11,'max_cpu_time':400})
    try:sol=opt.solve()
    except RuntimeError:sol=opt.debug
    x1=np.r_[1.,sol.value(x)];c=x1@U; h,f=model(c,240,321)
    print(tag,sol.stats().get('return_status'),sol.stats().get('iter_count'),float(-sol.value(opt.f)),h, f[:,:13].min(), 'cond',abs(c)@weights,flush=True)
    save(c,folder/f'{tag}.json');np.save(folder/f'{tag}.npy',c)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6]) if len(sys.argv)>6 else 995)
