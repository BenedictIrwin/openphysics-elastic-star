from pathlib import Path
src=Path(__file__).with_name('branches.py').read_text().split("if __name__=='__main__':\n tag=")[0]
exec(src)
tag='cd-restart';source=folder/'cd-0.npy'
for i,(n,g,target,b,ob) in enumerate([(19,'surfaceu',.375,1260,'budget'),(25,'free',0.,1310,'budget'),(36,'free',0.,999.99995,'compact')]):
 cap=b;objective=ob
 source=subproblem(source,f'{tag}-{i}',n,g,target,0,.8e-6)
