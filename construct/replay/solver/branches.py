from adaptive import *
from pathlib import Path
src=Path(__file__).with_name('adaptive.py').read_text()
# Explore the response to different central pressures, then release the constraint.
src=src.replace('opt.subject_to(Y[:,0]==','opt.subject_to(pc>=LOW)\n    opt.subject_to(pc<=HIGH)\n    opt.subject_to(Y[:,0]==')
src=src[:src.index("if __name__=='__main__'")]
if __name__=='__main__':
 for i,p in enumerate(map(float,sys.argv[2:])):
    scope=dict(__name__='branches',LOW=p-.006,HIGH=p+.006)
    exec(compile(src,'pressure constrained','exec'),scope)
    scope['run']('p3',f'pc{sys.argv[1]}-{i}',15,.0001,130,999.98)
    scope['LOW']=0.0
    scope['HIGH']=1.
    try:scope['run'](f'pc{sys.argv[1]}-{i}',f'branch{sys.argv[1]}-{i}',23,.000025,160,999.98)
    except (ValueError,AssertionError): pass
