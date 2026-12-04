from reduced import *
import reduced as rd
def cases():
    orig=rd.rule.copy()
    cases=[]
    for i in range(len(orig)):
        cases.append((f'center-{i}',orig[:i]+orig[i+1:]+[(1,0,0)]))
    for j in [0,1,2,3]:
        index={0:1,1:3,2:5,3:8}[j]
        cases.append((f'surface-{j}',orig[:index]+orig[index+1:]+[(j,1,1)]))
    # Continue a branch with two center contacts and a single outer longitudinal contact.
    for i in [2,4,7]:
        cases.append((f'switch-{i}',orig[:i]+orig[i+1:]+[(3,0,.35)]))
    for name,rule in cases:yield name,rule
if __name__=='__main__':
    for k,(name,rules) in enumerate(cases()):
        if k%2!=int(sys.argv[1]):continue
        rd.rule=rules
        try:rd.run('face.npy',name,128,.035,40,[4,5])
        except Exception as ex:print(name,type(ex).__name__,str(ex),flush=True)
