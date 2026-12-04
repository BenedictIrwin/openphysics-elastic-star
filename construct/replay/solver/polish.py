from extend import *
def polish(source,tag,n=64,m=37,margin=0.0001,limit=480,blocks=6):
    folder=root.parent/'candidates'
    x=from_c(np.load(folder/f'{source}.npy')); bounds=200.
    @lru_cache(64)
    def calc(key):
        z=np.r_[1.,np.frombuffer(key)]
        c=z@U
        h,s=model(c,n,m)
        # Keep separate constraints at different radii for competing acoustic extrema.
        flat=np.stack([v.min(0) for v in np.array_split(s[:,:13],blocks)]).ravel()
        return np.r_[h[0],h[1]-max(.0005,margin*5),950-abs(c)@weights,h[3]-.0001,flat-margin,s[:,13].min()+1e-9]
    ev=lambda x:calc(x.tobytes())
    best=[0];count=[0]
    def cap(x):
        count[0]+=1
        if count[0]%10:return
        f=ev(x)
        if f[1:].min()>=-1e-7 and f[0]>best[0]:
            best[0]=f[0]
            c=np.r_[1.,x]@U
            np.save(folder/f'{tag}-best.npy',c)
            save(c,folder/f'{tag}-best.json')
    r=minimize(lambda x:-ev(x)[0],x[1:],method='SLSQP',
        constraints=dict(type='ineq',fun=lambda x:ev(x)[1:]),callback=cap,
        bounds=[(-bounds,bounds)]*(M-1),options=dict(ftol=1e-11,eps=1.e-7,maxiter=limit))
    c=np.r_[1.,r.x]@U
    h,s=model(c,260,331)
    print(tag,r.nit,r.message,ev(r.x)[:4],ev(r.x)[1:].min(),'fine',h[:2],s[:,:13].min(),flush=True)
    np.save(folder/f'{tag}.npy',c);save(c,folder/f'{tag}.json')
if __name__=='__main__':
    src,tag=sys.argv[1:3]
    polish(src,tag,int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]))
