from budget import *
import budget as b
from pathlib import Path
def phase(starting,tag,caps):
    p=starting
    for idx,cap in enumerate(caps):
        c=np.load(p)
        un=np.flatnonzero(abs(c)<1e-5).tolist()
        if cap<999:un=un[:3]
        b.CAP=cap-.00001
        name=f'{tag}-{idx}-{int(cap)}'
        try:b.run(p,name,128,.035,45,un)
        except Exception as e:print('failed',type(e).__name__,str(e),flush=True);break
        p=name+'.npy'
        c=np.load(p);h,g=model(c,360,1301)
        print('BRANCH',p,h[:2],g[:,:13].min(),abs(c)@weights,flush=True)
        if h[0]<.1:break
if __name__=='__main__':
 if sys.argv[1]=='up':
    phase('face.npy','jump-up',[1150,1350,1600,1950,2300,2600,2200,1800,1450,1200,1000])
 else:
    phase('face.npy','jump-down',[850,690,560,460,380,320,400,550,700,850,1000])
