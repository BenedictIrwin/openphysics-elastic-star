from pathlib import Path
import sys
source=Path(__file__).with_name('cones.py').read_text()
a="    Y0=initial(x0,r0,N,data,rhs)"
b="""    from scipy.signal import find_peaks
    _,g=model(c,260,1401)
    pts=list(np.linspace(0,1,N+1))
    for j in (4,5,6,11):
        for i in find_peaks(-g[:,j])[0]:
            t=i/1400
            if g[i,j]<.002:
                near=np.argmin(abs(np.array(pts)-t))
                if near==0 or near==len(pts)-1: continue
                if abs(pts[near]-t)<.18/N: pts[near]=t
                else: pts.append(t)
    nodes=np.sort(pts);N=len(nodes)-1
    Y0=initial(x0,r0,nodes,data,rhs)"""
source=source.replace(a,b).replace('def initial(x,R,N,data,rhs):','def initial(x,R,nodes,data,rhs):').replace('grid=np.linspace(0,R,N+1)','grid=R*nodes').replace('assert len(sol.t)==N','assert len(sol.t)==len(nodes)-1')
source=source.replace('rv=R/N','rr=R*ca.DM(nodes)').replace('rhs(x,rv*i,Y[:,i])','rhs(x,rr[i],Y[:,i])').replace('        ym=(Y[:,i]', '        rv=rr[i+1]-rr[i]\n        ym=(Y[:,i]').replace('rhs(x,rv*(i+.5),ym)','rhs(x,(rr[i]+rr[i+1])/2,ym)')
source=source.replace('opt.minimize(-(R**2*Y[2,-1]))','''opt.subject_to(opt.bounded(-25,cc-ca.DM(c),25))
    opt.minimize(-30*(R**2*Y[2,-1])+1e-8*ca.sumsqr(cc-ca.DM(c)))''').replace('np.abs(c)+.01','np.abs(c)+1e-8')
source=source.replace("'mu_strategy':'adaptive'", "'mu_strategy':'monotone','mu_init':1e-5,'bound_push':1e-7,'slack_bound_push':1e-7,'bound_frac':1e-7,'slack_bound_frac':1e-7")
exec(compile(source,'warm limit','exec'))
