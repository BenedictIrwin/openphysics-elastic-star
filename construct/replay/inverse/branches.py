from pathlib import Path
s=Path(__file__).with_name('geometry.py').read_text().split("if __name__=='__main__':")[0]
k=s.index('    # The upper acoustic cone')
s=s[:k]+"""    from scipy.signal import find_peaks
    from numpy.polynomial import polynomial as poly
    ng=1401
    pred,cs=model(c,290,ng)
    extra={0.,1.}
    for j in [4,5,6,10,11]:
        for r in find_peaks(-cs[:,j])[0]:
            if cs[r,j]<.04:extra.update([r/(ng-1),(r-1)/(ng-1),(r+1)/(ng-1)])
    tg=np.unique(np.r_[t,np.linspace(0,1,31),np.array(sorted(extra))**2])
    BI=BarycentricInterpolator(t,np.eye(n+1),rng=53)
    im=ca.DM(BI(tg));dv=ca.DM(BI.derivative(tg))
    vv=im@v
    uu=vv*(1-2*R**2*ca.DM(tg)*(im@mu))*(1+ca.DM(tg)*(dv@v)/vv)**2
    spher=ca.horzcat(*[(uu-1)**i*(vv-1)**j for i,j in keys])
    col=ca.horzsplit(spher@co.T)
    af1,af2,F11,F12,F22,F23,G0=col[7:]
    opt.subject_to(-F11>=margin);opt.subject_to(-F22>=margin)
    opt.subject_to(af2+vv*(F22-F23)>=margin)
    ar=ca.vertcat(1,shifted)
    # Support the acoustic cone by its exact tangent at the starting law at each evaluation radius.
    mu_init=BI(tg)@mu0;v_init=BI(tg)@v0
    u_init=v_init*(1-2*R0**2*tg*mu_init)*(1+tg*(BI.derivative(tg)@v0)/v_init)**2
    eval0=np.array([(u_init-1)**i*(v_init-1)**j for i,j in keys]).T@(np.r_[1,coeff0]@basis.reshape(len(P),-1)).reshape(len(keys),14)
    aa,bb=np.maximum(-eval0[:,9],2e-8),np.maximum(-eval0[:,11],2e-8)
    y0=ca.DM(np.clip(np.sqrt(bb/aa),1e-4,1e4))
    for rat in [1.,.65,1.5]:
        hyp=-rat*y0*F11-F22/(rat*y0)
        opt.subject_to(hyp-2*(F12+G0)>=margin);opt.subject_to(hyp+2*F12>=margin)
"""+s[k:]
s=s.replace('ca.sum1(a)<=999.998','ca.sum1(a)<=cap')
s=s.replace('    opt.minimize(50*cost)',"""    if objective=='budget':
        opt.subject_to(C>=.3943635)
        if goal in descriptors:opt.minimize(ca.sum1(a)/1000+5*(descriptors[goal]-target)**2)
        else: opt.minimize(ca.sum1(a)/1000)
    else:opt.minimize(50*cost)""")
s=s.replace('abs(cc)@weights>1050','abs(cc)@weights>cap+3').replace("'max_iter':180","'max_iter':155")
s=s.replace('cap+3:', 'cap+3:')
exec(compile(s,__file__,'exec'))
if __name__=='__main__':
 tag=sys.argv[1];goal=sys.argv[2];target=float(sys.argv[3]);source=Path(sys.argv[4]).resolve()
 for i,(N,k,x,budget,ob) in enumerate([(16,goal,target,1350,'compact'),(19,goal,target,1260,'budget'),(25,'free',0.,1310,'budget'),(31,'free',0.,999.99995,'compact'),(36,'free',0.,999.99995,'compact')]):
    cap=budget;objective=ob
    source=subproblem(source,f'{tag}-{i}',N,k,x,0,.25e-6 if i>=3 else 1e-6)
