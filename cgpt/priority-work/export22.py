"""Join the two enclosures in the standard project tableau format."""
from pathlib import Path
import sys,json
from types import SimpleNamespace
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'exact-stage-gaps'))
from order18 import ball,Q,power,nonzero,rigorous_join,write
def dec(v):
    if len(v)==2 and isinstance(v[0],int):
        lo,hi=v
        m=(lo+hi)//2
        return ball.B(m,hi-m)
    return list(map(dec,v))
(A,c,z,H,rho,physical,(d,a)),L,B,marks=dec(json.loads(Path(sys.argv[1]).read_text()))
S=SimpleNamespace(A=A,c=c,z=z,n=len(c))
A,b=rigorous_join(L,[(1,19)]+list(zip(marks,range(26,30))),B,S,rho,H,physical,a,d,10,9)
delta=23*sum(bi*power(sum(r,Q(0)),22) for r,bi in zip(A,b))-1
assert len(b)==56 and nonzero(delta)
print('Order-23 bush defect:',ball.show(delta))
write(here/'s56-p22.txt',A,b,22)
