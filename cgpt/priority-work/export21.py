from pathlib import Path
import sys,json,tempfile,subprocess
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'exact-stage-gaps'))
from order18 import Q,F,sqrt,ball,power,nonzero,rigorous_join,write
from types import SimpleNamespace
def dec(x):
    if len(x)==2 and isinstance(x[0],int): return ball.B((x[0]+x[1])//2,(x[1]-x[0]+1)//2)
    return list(map(dec,x))
A,c,z,H,rho,phys,(d,a)=dec(json.loads(Path(sys.argv[1]).read_text()))
ys=list(map(F,sys.argv[2:]));S=SimpleNamespace(A=A,c=c,z=z,n=len(c))
with tempfile.TemporaryDirectory() as tmp:
    f=Path(tmp)/'dense.json'
    subprocess.run([sys.executable,'-B',str(here.parent/'exact-stage-gaps/dense10.py'),str(f),*map(str,ys)],check=True)
    mats=json.loads(f.read_text())
theta=sqrt(Q(3))+sqrt((7+2*sqrt(Q(7)))/21)
def coeff(v):
    x=Q(0)
    for t in v[::-1]:x=x*theta+Q(t)
    return x
L,B=[[[coeff(v) for v in r] for r in M] for M in mats]
A,b=rigorous_join(L,[(1,15)]+list(zip(ys,[23,24,25])),B,S,rho,H,phys,a,d,9,9)
defect=22*sum(w*power(sum(r,Q(0)),21) for r,w in zip(A,b))-1
assert len(b)==52 and nonzero(defect)
print('Order-22 bush defect',ball.show(defect))
write(here/'s52-p21.txt',A,b,21)
