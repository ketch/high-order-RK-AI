"""Isolate the case-2 opening root and the nine visible parameters of RK(31,16)."""
from pathlib import Path
from itertools import permutations
from math import factorial
from fractions import Fraction
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'realization/checks/order15_28'))
import build28 as b
from iv import iv, val, newton, krawczyk
coeff=[250000,-2720000,13914000,-44001000,95712800,-151248000,179000760,-161240040,111164817,-58423320,23060256,-6634368,1316160,-161280,9216]
def pair(g,f):
    return sum(a*sum(v*Fraction(factorial(i)*factorial(j),factorial(i+j+1)) for j,v in enumerate(f)) for i,a in enumerate(g))
def system(v):
    xi,*params=v
    c,D,X=params[-3:]
    left=b.left_functionals(xi,*params[:6])['U']
    o=b.J([0,1,0,-2*(D+1),2*(D+1),-3*(D+1)/5])
    bases=[o,[0]+o,[0,0]+o,b.J(o)]
    bases=[[a/p for a,p in zip(g,b.pw(c,len(g)-1))] for g in bases]
    g=bases[-1]
    M=[[pair(t,l) for l in left] for t in bases]
    from math import prod
    determinant=sum((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))*prod(M[i][p[i]] for i in range(4)) for p in permutations(range(4)))
    return [b.ev(coeff,xi)]+[pair(t,l) for t in [b.J(g),b.mul(b.lin(X),g)] for l in left]+[determinant]
def run():
    tab=root/'realization/one_more/order16_31/methods/s31_p16_first.txt'
    v=list(map(iv,tab.read_text().splitlines()[1].split(' = ')[1].split()))
    xi=newton(lambda u:[b.ev(coeff,u[0])],[iv('1.02538122293959')],5)[0]
    center=[xi]+v[:9]
    status,box=krawczyk(system,center,iv("1e-80").mag())
    assert status=='PASSED'
    return box,v[9:]
if __name__=='__main__':run()
