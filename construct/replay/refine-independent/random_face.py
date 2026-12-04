from reduced import *
from scipy.linalg import null_space
from pathlib import Path
def search(seed,total):
    rng=np.random.default_rng(seed)
    pool=[Path('face.npy'),Path('../candidates/brancha-1.npy'),Path('../candidates/local2fix.npy'),Path('../candidates/fixed3.npy')]
    out=Path('random');out.mkdir(exist_ok=True)
    best=-np.inf
    old=[]
    for i in range(total):
        p=pool[rng.integers(0,len(pool))] if rng.random()<.30 else pool[0]
        x=start(p);n=84
        c=(np.r_[1.,x[:-1]]@U)*weights
        h,g=data(x,n);_,s,V=np.linalg.svd(np.r_[g[::3,:5,1:].reshape(-1,23)/10,W/900,np.eye(23)/1000],full_matrices=False)
        B=V.T/s
        holes=rng.choice([0,1,2],p=[.12,.38,.50]); ids=list(np.argsort(abs(c))[:holes])
        sign=np.sign(c); sign[ids]=0; inds=np.where((abs(c)<.01)&(sign!=0))[0]
        sign[inds]=rng.choice([-1,1],len(inds))
        def obs(y):
            f=phys(y,n,ids,sign)
            return f[:,0],f[:,1:]@B
        f,j=obs(x)
        ns=null_space(j[1:]); z=ns@rng.normal(size=ns.shape[1])
        length=10**rng.uniform(-2.4,-.1)
        x+=B@(z*length/np.linalg.norm(z))
        try:
            for k in range(9):
                f,j=obs(x)
                if not np.isfinite(f).all():break
                if max(abs(f[1:]))<1e-6:break
                dz=np.linalg.lstsq(j[1:],-f[1:],rcond=2e-9)[0]
                if np.linalg.norm(dz)>1.:break
                x+=B@dz
            if not np.isfinite(f).all() or max(abs(f[1:]))>2e-5:continue
        except (ValueError,np.linalg.LinAlgError):continue
        c=np.r_[1.,x[:-1]]@U
        H,F=model(c,210,501); w=abs(c)@weights;mn=F[:,:13].min()
        excess=max(0,(w-1000)*2e-7)
        merit=H[0] - .035*max(0,-mn) - excess
        if H[0]>.394355 and merit>.394348 and w<1030:
            fn=out/f'{seed}-{i}.npy';np.save(fn,c)
            if np.random.default_rng(i+10).uniform()<.2 and len(pool)<12:pool.append(fn)
        if merit>best:
            best=merit;print('best',seed,i,H[:2],mn,w,merit,ids,flush=True)
if __name__=='__main__':search(int(sys.argv[1]),int(sys.argv[2]))
