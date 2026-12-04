from flat import *
from pathlib import Path
def run0(sgn,orb):
 x0,B,s,_,e,r=prep(); ib=np.linalg.inv(B);direc=r[:,0]; holes=[4,5]; n=144
 def dat(y,t):
    c=(np.r_[1.,y[:-1]]@U)*weights;ss=np.sign(c);ss[holes]=0;ss[orb]=sgn
    f=phys(y,n,holes,ss);j=f[:,1:]@B
    f[12+1+holes.index(orb),0]-=t/10
    return f[:,0],j
 def retract(y,t):
    for i in range(20):
        f,j=dat(y,t)
        if max(abs(f[1:]))<1e-8:break
        dz=np.linalg.lstsq(j[1:],-f[1:],rcond=1e-10)[0]
        if np.linalg.norm(dz)>1:break
        y+=B@dz
    return y
 x=x0.copy();pr=np.zeros(23)
 for ll in range(1,161):
    t=sgn*1.1*ll
    y=retract(x+pr,t)
    for i in range(5):
        f,j=dat(y,t)
        if np.max(abs(f[1:]))>.001:break
        nu=null_space(j[1:]); lm=np.r_[1,-np.linalg.lstsq(j[1:].T,j[0],rcond=1e-10)[0]]
        g=j[0]@nu;hh=[]
        for vec in nu.T:
            ds=2e-6*B@vec
            hh.append(lm@(dat(y+ds,t)[1]-dat(y-ds,t)[1])@nu/4e-6)
        hh=np.array(hh);es,A=np.linalg.eigh(-(hh+hh.T)/2);z=nu@A@((g@A)/np.maximum(es,1e-4));w=np.linalg.norm(z)
        if w>.04:z*=.04/w
        if w<1e-6:break
        ok=False
        for small in [1,.4,.15,.05,.015]:
            yn=retract(y+small*B@z,t)
            ff,jj=dat(yn,t)
            if ff[0]>f[0]-1e-12 and max(abs(ff[1:]))<2e-7:
                y=yn;ok=True;break
        if not ok:break
    cp=np.r_[1.,y[:-1]]@U;H,F=model(cp,260,801); mn=F[:,:13].min()
    print(sgn,t,H[0],H[1],mn,abs(cp)@weights,flush=True)
    if mn> -1e-6 and H[0]>.3943542 and abs(cp)@weights<1000.0001:
        tag=f"brace-{orb}-{sgn}-{ll}"
        np.save(tag+'.npy',cp);save(cp,tag+'.json')
    if not np.isfinite(H[0]) or max(abs(dat(y,t)[0][1:]))>.0001:break
    pr=y-x;x=y
if __name__=='__main__':run0(int(sys.argv[1]),int(sys.argv[2]))
