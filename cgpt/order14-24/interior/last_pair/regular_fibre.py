"""Geometric-fibre tests on the simple layer of the modular regular A1 discriminant."""
from itertools import permutations
from math import factorial
from fractions import Fraction
from pathlib import Path
import json,sys
from algebra_mod import *

def plus(rows):
    y=[]
    for a in rows:y=add(y,a)
    return y

def cofactor3(rows,j):
    cols=[i for i in range(4) if i!=j]
    terms=[]
    for perm in permutations(range(3)):
        sign=(-1)**(j+sum(i>v for k,i in enumerate(perm) for v in perm[k+1:]))
        r=[[sign],* [rows[i][cols[v]] for i,v in enumerate(perm)]]
        t=r[0]
        for q in r[1:]:t=times(t,q)
        terms.append(t)
    return plus(terms)

def necessity(S):
    H=[[y,-x] for x,y in zip(S,S[1:])]
    P=[cofactor3([H[i:i+4] for i in range(3)],j) for j in range(4)]
    def integral_test(shift,integ,r):
        terms=[]
        for i,pcoef in enumerate(P):
            n=i+shift
            m=r[n+integ-1]
            weight=elt(Fraction(factorial(n),factorial(n+integ)))
            term=scale(pcoef,weight)
            terms.append(times(term,m) if isinstance(m,list) else scale(term,m))
        return plus(terms)
    D=scale(integral_test(2,2,S),2);E0=integral_test(1,2,S)
    U=scale(integral_test(2,1,H),2);V=integral_test(1,1,H)
    fa=add(times(D,V),scale(times(E0,U),-1))
    powers=lambda z: [[1],z,times(z,z),times(z,times(z,z))]
    dp,ep=powers(D),powers(E0)
    fb=plus([times(z,times(dp[i],ep[3-i])) for i,z in enumerate(P)])
    return fa,fb

def run(base,prime,projection,normal):
    init(prime)
    h,d0,d1=map(read,Path(projection).read_text().splitlines())
    candidate=E(layer(h.p,1))
    data=json.loads((base/'end_checks/remaining.json').read_text())['regular']
    curve,*co=[parse(v.encode()) for v in Path(normal).read_text().splitlines()]
    shapes=[parse(v.encode()) for v in data['shape']]
    leading=signature('leading_x',ptr,ptr)
    guards=[parse(v.encode()) for v in data['nonzero']]
    def test():
        # If the simple intersection is transverse to perturbation of the
        # discriminant, the ratio of the two derivatives is the common x.
        x=reduced(d1)/reduced(d0)
        ev=lambda v:E(evaluate(v,x.p))
        assert E(leading(curve)).inv() and not ev(curve)
        for item in guards: assert ev(item).inv()
        phi=list(map(ev,co))
        assert phi[-1].inv() and phi[0].inv()
        common=gcd(phi,[i*v for i,v in enumerate(phi) if i])
        assert len(common)==2
        c=-common[0]
        physical=[ev(v)*c**(4-j) for j,v in enumerate(shapes)]
        assert physical[0].inv() and physical[-1].inv()
        S=[sum(z*Fraction(factorial(i)*factorial(j),factorial(i+j+2)) for i,z in enumerate(physical,1))
           for j in range(1,8)]
        F,B=necessity(S)
        assert len(F)==8 and len(B)==13
        assert elt(F[-1]).inv() and elt(B[-1]).inv()
        g=gcd(F,B);assert len(g)==1
        return 'all guards and extreme coefficients units; opposite gcd one; deleting either equation retains positive degree'
    parts=all_fibres(candidate,test)
    assert sum(n for n,s in parts)==deg(candidate.p)
    assert deg(candidate.p)==1728
    print('[M] regular A1 at',prime,'complete simple layer, geometric degree and result',parts)
if __name__=='__main__':
    run(Path(__file__).resolve().parents[1],int(sys.argv[1]),*sys.argv[2:])
