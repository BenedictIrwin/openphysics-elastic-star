from pathlib import Path
src=Path(__file__).with_name('geometry.py').read_text().split("if __name__=='__main__':")[0]
start=src.index('    # The upper acoustic cone')
end=src.index('    a=opt.variable',start)
replacement="""    from scipy.signal import find_peaks
    Lgrid=2301
    hdr,ftr=model(c,320,Lgrid)
    grid=set(np.linspace(0,1,53))
    for j in (4,5,6,10,11):
        idx=find_peaks(-ftr[:,j])[0]
        for i in idx[ftr[idx,j]<.01]:
            for w in [-.006,-.002,0,.002,.006]:grid.add(np.clip(i/(Lgrid-1)+w,0,1)**2)
    ts=np.array(sorted(grid)); pts=ca.DM(ts)
    I=BarycentricInterpolator(t,np.eye(n+1),rng=53)
    M0=ca.DM(I(ts)); M1=ca.DM(I.derivative(ts))
    vp=M0@v; gp=1-2*R**2*pts*(M0@mu)
    up=vp*gp*(1+pts*(M1@v)/vp)**2
    mons=ca.horzcat(*[(up-1)**i*(vp-1)**j for i,j in keys])
    rhoa,pa,pta,ma,Ea,qda,qha,f1,f2,f11,f12,f22,f23,G=ca.horzsplit(mons@co.T)
    opt.subject_to(f1>=.02);opt.subject_to(f2>=.02)
    # Smooth Lorentz cones for all-angle causality on a separate, adaptively refined radial mesh.
    H=opt.variable(len(ts));A=-f11;B=-f22
    opt.subject_to(H>=f12+G);opt.subject_to(H>=-f12)
    opt.subject_to(A+B-ca.sqrt((A-B)**2+4*H**2+margin**2)>=margin)
    opt.subject_to(-G>=margin)
    opt.subject_to(f2+vp*(f22-f23)>=margin)
    opt.subject_to(f23-f22>=margin)
    opt.subject_to(f1+vp*G>=margin);opt.subject_to(f2+up*G>=margin)
    opt.subject_to(f1+2*up*f11>=margin);opt.subject_to(f2+2*vp*f22>=margin)
    opt.set_initial(H,.01)
    """
# H need not be positive but choosing zero is possible if both bounds are negative.
src=src[:start]+replacement+'\n'+src[end:]
# Preserve sparse-profile descriptor variables from collocation mesh.
src=src.replace("    a=opt.variable(len(P));", "    rho,p,pt,md,E,qd,qh,f1,f2,f11,f12,f22,f23,G=ca.horzsplit(mon@co.T)\n    a=opt.variable(len(P));")
src=src.replace("'max_iter':180","'max_iter':195")
src=src.replace('999.998','999.99995').replace('stab>=.0001015','stab>=.0001025')
exec(compile(src, __file__,'exec'))
if __name__=='__main__':
    source=Path(sys.argv[1]).resolve();tag=sys.argv[2];goal=sys.argv[3];target=float(sys.argv[4])
    for i,(N,k,x,guard) in enumerate([(23,goal,target,1.2e-6),(32,'free',0.,6e-7),(42,'free',0.,3e-7)]):
        source=subproblem(source,f'{tag}-{i}',N,k,x,0,guard)
