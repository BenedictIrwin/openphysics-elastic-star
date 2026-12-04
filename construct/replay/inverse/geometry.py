"""Search stellar geometries in s=(r/R)^2, eliminating mass and material compatibility."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'solver'))
from extend import *
from adaptive import physics, initial
import casadi as ca
from scipy.interpolate import BarycentricInterpolator
from copy import deepcopy

def subproblem(seed, tag, n, goal, target=0., seednum=0, margin=4e-6):
    c=np.load(seed)
    coeff0=from_c(c)[1:]
    star=model(c,1400,51)[0]
    R0=star[2]
    if R0<.6: raise ValueError('no initial surface')
    t=(1-np.cos(np.arange(n+1)*np.pi/n))/2
    D=BarycentricInterpolator(t,np.eye(n+1),rng=53).derivative(t)
    D=ca.DM(D)
    rhs,material=physics()
    ys=initial(coeff0,R0,np.sqrt(t),material,rhs)
    # Physical initial profiles copied solely from this investigation's shooting seeds.
    mu0=ys[2]
    v0=ys[1]**(2/3)
    l0=ys[5]/ys[4]*np.exp(-3*ys[3])*np.sqrt(1-2*(R0**2*t)*mu0)
    opt=ca.Opti()
    shifted=opt.variable(len(P)-1); R=opt.variable()
    mu=opt.variable(n+1);v=opt.variable(n+1);L=opt.variable(n+1)
    tau=ca.DM(t);g=1-2*R**2*tau*mu
    vs=D@v
    u=v*g*(1+tau*vs/v)**2
    x=ca.vertcat(1,shifted)
    ww=np.zeros((len(keys),len(keys)))
    for a,(i,j) in enumerate(keys):
        for b,(k,l) in enumerate(keys):
            if i>=k and j>=l:ww[a,b]=comb(i,k)*comb(j,l)
    basis=np.einsum('jq,qkb,kl->jlb',U,base,ww);basis[np.abs(basis)<1e-9]=0
    co=ca.reshape(ca.DM(basis.reshape(len(P),-1).T)@x,14,len(keys))
    mon=ca.horzcat(*[(u-1)**i*(v-1)**j for i,j in keys])
    rho,p,pt,md,E,qd,qh,f1,f2,f11,f12,f22,f23,G=ca.horzsplit(mon@co.T)
    df=D@p;dm=D@mu;dg=D@g
    q=pt-p;chi=3*(md[0]+E[0])
    grav=R**2*tau*(mu+p)/g
    rp=2*q-(rho+p)*grav
    force=4*(qd-q)**2/md+2*q-6*qh-4*rp+(6*q-rp)*grav-2*R**2*tau*(rho+p)*p/g
    effective=L*((3*md+6*E-L)/md-3*grav+tau*dg/g)-force
    opt.subject_to(mu[0]==1/3);opt.subject_to(v[0]==1)
    opt.subject_to(L[0]==chi)
    opt.subject_to((3*mu+2*tau*dm-rho)[1:]==0)
    opt.subject_to((2*tau*df-rp)[1:]/tau[1:]==0)
    opt.subject_to((2*tau*(D@L)-effective)[1:]/tau[1:]==0)
    opt.subject_to(p[-1]==0)
    # Integrate the additive gravitational potential in these coordinates by spectral quadrature.
    weights0=np.polynomial.chebyshev.chebfit(2*t-1,np.eye(n+1),n)
    weights0=np.polynomial.chebyshev.chebint(weights0,axis=0)
    w=.5*(np.polynomial.chebyshev.chebval(1,weights0)-np.polynomial.chebyshev.chebval(-1,weights0))
    phi=ca.dot(ca.DM(w),R**2*(mu+p)/(2*g))
    stab=L[-1]*ca.exp(3*phi)/(ca.sqrt(g[-1])*chi)
    opt.subject_to(stab>=.0001015)
    opt.subject_to(opt.bounded(.5,R,2.5))
    opt.subject_to(g>=.10);opt.subject_to(opt.bounded(.04,v,2.7)); opt.subject_to(opt.bounded(.02,u,3.))
    opt.subject_to(md>=.05);opt.subject_to(chi>=.05);opt.subject_to(p[0]>=.025);opt.subject_to(rho>=p)
    opt.subject_to(pt>=0);opt.subject_to(rho>=pt);opt.subject_to(f1>=.02);opt.subject_to(f2>=.02)
    # The upper acoustic cone has linear supporting planes for every positive q.
    opt.subject_to(-f11>=margin); opt.subject_to(-f22>=margin);opt.subject_to(-G>=margin)
    for y in np.exp(np.linspace(-6,6,13)):
        mrg=-y*f11-f22/y
        opt.subject_to(mrg-2*(f12+G)>=margin);opt.subject_to(mrg+2*f12>=margin)
    opt.subject_to(f2+v*(f22-f23)>=margin)
    opt.subject_to(f23-f22>=margin)
    opt.subject_to(f1+v*G>=margin);opt.subject_to(f2+u*G>=margin)
    opt.subject_to(f1+2*u*f11>=margin);opt.subject_to(f2+2*v*f22>=margin)
    a=opt.variable(len(P));cc=ca.DM(U.T)@x
    wc=cc*ca.DM(weights)
    opt.subject_to(a>=wc);opt.subject_to(a>=-wc);opt.subject_to(ca.sum1(a)<=999.998)
    C=R**2*mu[-1]
    descriptors={'surfacev':v[-1],'midv':v[n//2],'centerp':p[0],
                 'centershear':1+(f22[0]-f23[0])/f2[0],
                 'surfaceu':u[-1], 'centermod':-2*f11[0]/f1[0],
                 'midmod':-2*u[n//2]*f11[n//2]/f1[n//2],
                 'surfacemod':-2*u[-1]*f11[-1]/f1[-1],
                 'midshear':1+v[n//2]*(f22[n//2]-f23[n//2])/f2[n//2],
                 'surfacep':pt[-1],'surface_rho':rho[-1]}
    cost=-C
    if goal in descriptors:
        # A selective continuation in profile shape before releasing it in the next solve.
        cost+=2*(descriptors[goal]-target)**2
    if goal=='new':
        rng=np.random.default_rng(seednum)
        # Perturb the full interior geometry and suppress highly oscillatory initial data.
        mu0=mu0+target*t*rng.uniform(-.08,.08)*np.sin(np.pi*t)
        v0=v0+target*t*rng.uniform(-.06,.06)*(1+.6*np.cos(np.pi*t))
        l0=l0*(1+target*t*rng.uniform(-.18,.18))
    opt.minimize(50*cost)
    opt.set_initial(shifted,coeff0);opt.set_initial(R,R0)
    opt.set_initial(mu,mu0);opt.set_initial(v,v0);opt.set_initial(L,l0);opt.set_initial(a,abs(c)*weights+.01)
    opt.solver('ipopt',{'print_time':False},{'print_level':0,'max_iter':180,'tol':1e-8,'acceptable_tol':2e-7,'acceptable_iter':8,'mu_strategy':'adaptive','bound_relax_factor':1e-11})
    try:s=opt.solve()
    except RuntimeError:s=opt.debug
    cc=np.r_[1.,s.value(shifted)]@U
    true,feas=model(cc,420,1801)
    print(tag,s.stats()['return_status'],s.stats()['iter_count'],s.value(C),true[:2],feas[:,:13].min(),abs(cc)@weights,{k:round(float(s.value(z)),5) for k,z in descriptors.items()},flush=True)
    if not np.isfinite(true).all() or true[0]<.335 or true[1]<-.12 or feas[:,:13].min()<-.12 or abs(cc)@weights>1050:
        return seed
    np.save(folder/(tag+'.npy'),cc);save(cc,folder/(tag+'.json'))
    return folder/(tag+'.npy')

if __name__=='__main__':
    source=Path(sys.argv[1]).resolve();tag=sys.argv[2];goal=sys.argv[3];target=float(sys.argv[4]);seednum=int(sys.argv[5])
    for i,(N,k,x) in enumerate([(14,goal,target),(22,goal,target),(22,'free',0.),(35,'free',0.)]):
        source=subproblem(source,f'{tag}-{i}',N,k,x,seednum)
