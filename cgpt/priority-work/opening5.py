"""Exact 15-stage opening and degree-nine free row. Uses a quadratic algebra over Q[k]."""
from fractions import Fraction as F
from math import prod,factorial
from pathlib import Path
from types import SimpleNamespace
import sys,sympy as sy
from sympy import QQ
base=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base/'realization/moderate/explicit20to22'))
import openings as op, real
t=sy.Symbol('t')
poly=sy.Poly(216*t**5-738*t**4+723*t**3+72*t**2-346*t+48,t)
assert poly.is_irreducible and poly.count_roots(F(149,1000),F(150,1000))==1
K=QQ.alg_field_from_poly(poly)
k=K.unit
disc=None
class E:
    def __init__(self,a,b=0):self.a=K.convert(a);self.b=K.convert(b)
    def __bool__(self):return bool(self.a or self.b)
    def __neg__(self):return E(-self.a,-self.b)
    def __add__(self,y):
        y=q(y);return E(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __sub__(self,y):return self+-q(y)
    def __rsub__(self,y):return q(y)+-self
    def __mul__(self,y):
        y=q(y);return E(self.a*y.a+(self.b*y.b*disc if self.b and y.b else 0),self.a*y.b+self.b*y.a)
    __rmul__=__mul__
    def __truediv__(self,y):
        y=q(y)
        if not y.b:return E(self.a/y.a,self.b/y.a)
        z=self*E(y.a,-y.b);den=y.a*y.a-y.b*y.b*disc
        return E(z.a/den,z.b/den)
    def __rtruediv__(self,y):return q(y)/self
    def __pow__(self,n):
        if n<0:
            assert not self.b and self.a==K.convert(10)
            return F(1,10**(-n)) # exact zero-test threshold used by original routines
        if n==0:return q(1)
        z=self**(n//2);return z*z*self if n%2 else z*z
    def __lt__(self,y):return abs(self)<y
    def __gt__(self,y):return abs(self)>y
    def __abs__(self):return int(bool(self))
def q(x):return x if isinstance(x,E) else E(F(x) if isinstance(x,str) else x)
def sqrt(x):
    global disc
    assert not x.b
    disc=x.a
    # The discriminant is positive at the real opening 5. Bound it on a
    # refined rational isolating interval by interval Horner evaluation.
    lo,hi=poly.refine_root(F(149,1000),F(150,1000),eps=sy.Rational(1,10**35))
    z=lo*0;w=z
    for coeff in disc.to_list():
        values=[a*b for a in (z,w) for b in (lo,hi)]
        z=min(values)+sy.Rational(coeff);w=max(values)+sy.Rational(coeff)
    assert z>0
    return E(0,1)
def run(hidden=('0.28','0.71','0.23','0.41','0.57'), swap=False, order=('w','p','p','w')):
    ops=SimpleNamespace(fsum=lambda x:sum(x,q(0)),fdot=lambda x,y:sum((a*b for a,b in zip(x,y)),q(0)),sqrt=sqrt,
                        ff=lambda d,i:factorial(d)//factorial(d-i) if d>=i else 0)
    for mod in (op,real):mod.mpf=q;mod.mp=ops;mod.TOL=lambda:F(1,10**20)
    op.p3=[q(0),q(F(1,2)),q(F(-3,2)),q(1)]
    S,W=op.build15('IIa',E(k),list(map(q,hidden)),order,swap,False)
    # Verify by induction on word length, including every pre-existing row.
    # Paired exact stage/monomial columns span all words at each length.
    op.row9(S,W)
    v,om,u,ju,bb=W[:5]
    def certify_kernel(j,polys):
        cols=[op.pad(f,j) for f in polys]
        assert all(not op.ap(f[:j+1],g) for o,f,r in S.rows if o>=j for g in cols)
        d=len(real.rref(cols)[1])
        assert d==len(S.U(j))
        print('Exact opening kernel in degree',j,'has dimension',d)
    certify_kernel(7,[u,bb])
    B=[u,op.s_(u),ju,bb,op.J(bb)]
    certify_kernel(8,B)
    certify_kernel(9,B+[op.J(t) for t in B]+[op.s_(t) for t in B])
    cols=[(S.z,q(1))]
    for h in range(10):
        for o,f,r in S.rows:
            if o>=h:
                assert all(not (sum((a*b for a,b in zip(r,v)),q(0))-c*f[h]) for v,c in cols),(h,o,len(r))
        if h==9:break
        cand=[]
        for v,c in cols:
            cand.append([sum((a*b for a,b in zip(row,v) if a and b),q(0)) for row in S.A]+[c/(h+1)])
            cand.append([a*b for a,b in zip(S.c,v)]+[c])
        # Eliminate normalized columns only for picking independent original
        # columns. They generate the same linear space.
        _,ids=real.rref(list(zip(*cand)))
        cols=[(cand[i][:-1],cand[i][-1]) for i in ids]
    print('All 1023 words through length nine covered; all declared rows and the additional degree-nine row verified.')
    return S
if __name__=='__main__':run()
