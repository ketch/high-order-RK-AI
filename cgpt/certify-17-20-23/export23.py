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
A,b=rigorous_join(L,[(1,19)]+list(zip(marks,range(26,30))),B,S,rho,H,physical,a,d,10,10)
delta=24*sum(bi*power(sum(r,Q(0)),23) for r,bi in zip(A,b))-1
assert len(b)==60 and nonzero(delta)
print('Order-24 bush defect:',ball.show(delta))
write(here/'s60-p23.txt',A,b,23)

from fractions import Fraction
ref=here.parents[1]/'realization/moderate/explicit9/methods/erk23_60_a.txt'
stored={}
for line in ref.read_text().splitlines():
    fields=line.split()
    if fields and fields[0] in ('a','b'):
        i=int(fields[1])-1
        j=int(fields[2])-1 if fields[0]=='a' else None
        stored[i,j]=Fraction(fields[-1])
worst=Fraction(0)
for i,bi in enumerate(b):
    for j,x in [(None,bi)]+list(enumerate(A[i][:i])):
        n=stored.get((i,j),Fraction(0))
        worst=max(worst,Fraction((x-Q(n)).mag(),ball.ONE)/max(1,abs(n)))
assert worst<Fraction(1,10**50)
print('All',len(b)*(len(b)+1)//2,'coefficients verified, maximum scaled distance to the stored tableau:',float(worst))
