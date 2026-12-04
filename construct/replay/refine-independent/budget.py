from ad import *
from scipy.linalg import null_space
from itertools import pairwise
import sys
rule=[(0,.66,.94),(0,.94,1),(1,.4,.76),(1,.76,1),(2,.15,.68),(2,.68,.95),(2,.95,1),(3,.49,.58),(3,.925,.975)]
CAP=999.99999
W=np.r_[U[1:]*weights,np.zeros((1,23))].T
def minjet(v,lo,hi):
    n=len(v)-1;l=round(lo*n);r=round(hi*n)
    k=l+np.argmin(v[l:r+1,0]); m=np.clip(k,2,n-2)
    # Fourth-order interpolation of both the minimum and its parameter gradient.
    f=v[m-2:m+3,0]
    c=np.polynomial.polynomial.polyfit(np.arange(-2,3),f,4)
    a,b=max(l-m,-2),min(r-m,2)
    der=np.polynomial.polynomial.polyder(c)
    der2=np.polynomial.polynomial.polyder(der)
    t=float(k-m)
    for _ in range(4):
        h=np.polynomial.polynomial.polyval(t,der2)
        if h<1e-15:break
        t=np.clip(t-np.polynomial.polynomial.polyval(t,der)/h,a,b)
    vv=v[k];t0=t
    w=np.array([np.prod([(t-j)/(i-j) for j in range(-2,3) if j!=i]) for i in range(-2,3)])
    z=w@v[m-2:m+3]
    return z if z[0]<=vv[0] else vv

def phys(x,n,holes,sign,debug=False):
    h,g=data(x,n)
    c=(np.r_[1.,x[:-1]]@U)*weights
    con=[h[2],h[1]-np.r_[.000103,np.zeros(23)]]
    for j,l,r in rule:con.append(minjet(g[:,j,:],l,r)-np.r_[3.0e-7,np.zeros(23)])
    con.append(np.r_[c@sign-CAP,sign@W]/100)
    for j in holes:con.append(np.r_[c[j],W[j]]/10)
    return np.r_[h[0,None,:],con]

def run(path,tag,n,trust,loops,holes):
    x=start(path)
    c=(np.r_[1.,x[:-1]]@U)*weights; sign=np.sign(c); sign[holes]=0
    h,g=data(x,n)
    mat=np.r_[g[::max(n//50,1),:5,1:].reshape(-1,23)/12,W/900,np.eye(23)/5000]
    _,s,v=np.linalg.svd(mat,full_matrices=False);B=v.T/s
    def tom(x):
        f=phys(x,n,holes,sign)
        return f[:,0],f[:,1:]@B
    def retract(x):
        for k in range(12):
            f,j=tom(x)
            if max(abs(f[1:]))<3e-10:break
            inc=np.linalg.lstsq(j[1:],-f[1:],rcond=None)[0]
            x=x+B@inc
        return x
    x=retract(x)
    for i in range(loops):
        f,j=tom(x);s=j[1:];g=j[0]
        if np.max(abs(f[1:]))>.03: break
        nul=null_space(s,rcond=1e-11)
        multipliers=np.linalg.lstsq(s.T,g,rcond=1e-12)[0]
        cof=np.r_[1,-multipliers]
        g0=g@nul
        if i%3==0:
            c=np.r_[1.,x[:-1]]@U;T,S=model(c,510,2101)
            print(i,tag,f[0],T[:2],S[:,:13].min(),abs(c)@weights,np.linalg.norm(g0),trust,holes,flush=True)
            if T[1]>.0001 and S[:,:13].min()>-4e-8 and abs(c)@weights<CAP+1e-4:
                save(c,tag+'-ok.json');np.save(tag+'-ok.npy',c)
        # Reduced objective curvature along the manifold includes its normal curvature.
        curv=[]
        for col in nul.T:
            eps=4e-6; dx=B@col*eps
            jm=tom(x-dx)[1];jp=tom(x+dx)[1]
            curv.append(cof@((jp-jm)/(2*eps))@nul)
        curv=np.array(curv); e,V=np.linalg.eigh(-(curv+curv.T)/2)
        # Solve the trust-region quadratic maximization in the tangent coordinates.
        gg=g0@V; lo=max(0,-e.min()+1e-12)
        damp=lo
        if np.linalg.norm(gg/(np.maximum(e+lo,1e-14)))>trust:
            from scipy.optimize import brentq
            damp=brentq(lambda t:np.linalg.norm(gg/np.maximum(1e-18,e+t))-trust,lo,1e8)
        ds=nul@V@(gg/np.maximum(e+damp,1e-14)); step=B@ds
        alpha=1
        acc=False
        for k in range(12):
            y=retract(x+alpha*step)
            v1,j1=tom(y); cy=(np.r_[1.,y[:-1]]@U)*weights
            crosses=np.where((sign*cy<-.002)&(sign!=0))[0]
            if np.isfinite(v1).all() and max(abs(v1[1:]))<1e-7 and v1[0]>f[0]+1e-12 and not len(crosses):
                x=y; acc=True;trust=min(.5,trust*1.35) if alpha>.7 else trust*.9;break
            elif len(crosses) and v1[0]>f[0] and alpha<.015:
                # A new coefficient sign boundary limits the current active face.
                j=crosses[np.argmin(sign[crosses]*cy[crosses])]
                holes.append(j);sign[j]=0;x=retract(x);acc=True;break
            alpha*=.5
        if not acc:
            trust*=.35
            if trust<1e-5:break
    c=np.r_[1.,x[:-1]]@U;save(c,tag+'.json');np.save(tag+'.npy',c)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),[int(a) for a in sys.argv[6:]])
