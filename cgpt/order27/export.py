"""Enclose Theorem E's tableau with the project's integer ball arithmetic."""
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from math import factorial, prod
from types import SimpleNamespace
import sys
from mpmath import mp
import ball
import parts

def rigorous_join(A1,st,B,S,rho,H,marks,a,d,K=12,e=12):
    Q=ball.Q
    BType=ball.B
    upper=lambda x:mp.mpf(x.mag())/ball.ONE
    def exponentiate(x,k):
        assert k>=0
        return prod([x]*k,start=Q(1))
    BType.__bool__=lambda x:x.m!=0 or x.r!=0
    BType.__pow__=exponentiate
    BType.__abs__=upper
    ops=SimpleNamespace(fsum=lambda xs:sum(xs,Q(0)),fprod=prod,
        beta=lambda i,j:Q(Fraction(factorial(i-1)*factorial(j-1),factorial(i+j-1))),
        nstr=lambda x,k:'')
    patches=[]
    for mod in (parts,sys.modules['second']):
        patches.append((mod,mod.mp,mod.mpf,mod.TOL))
        mod.mp,mod.mpf,mod.TOL=ops,Q,lambda:mp.mpf('1e-38')
    try:
        L=SimpleNamespace(n=len(A1),A=A1)
        P=SimpleNamespace(d=Q(d),marks=list(map(Q,marks)))
        with redirect_stdout(StringIO()):
            A,b=parts.join(L,Q(a),[(Q(x),i) for x,i in st],B,K,S,rho,H,P,e)
    finally:
        for mod,m,f,tol in patches:mod.mp,mod.mpf,mod.TOL=m,f,tol
    assert all(not A[i][j] for i in range(len(b)) for j in range(i,len(b)))
    c=[sum(row,Q(0)) for row in A]
    if (K,e)!=(12,12): return A,b
    v=28*sum((bi*ci**27 for bi,ci in zip(b,c)),Q(0))-1
    assert (v-Q('0.00227')).m > (v-Q('0.00227')).r
    assert (Q('0.00228')-v).m > (Q('0.00228')-v).r
    print('Order-28 bush residual is strictly between 0.00227 and 0.00228.',flush=True)
    return A,b

def write(path,A,b,p=27):
    mid=lambda x:mp.mpf(x.m)/ball.ONE
    entries=[(f'a {i+1} {j+1}',x) for i,row in enumerate(A) for j,x in enumerate(row[:i]) if x]
    entries += [(f'b {i+1}',x) for i,x in enumerate(b)]
    err=mp.mpf(0)
    lines=[f'# {len(b)}-stage explicit RK method of classical order {p} for nonlinear systems.',
           '# Decimal approximations of real algebraic coefficients.']
    for key,x in entries:
        value=mp.nstr(mid(x),85)
        rounding=x-ball.Q(value)
        den=max(1,(abs(x.m)-x.r)/mp.mpf(ball.ONE))
        err=max(err,mp.mpf(rounding.mag())/ball.ONE/den)
        lines.append(f'{key} {value}')
    assert err<mp.mpf('1e-45')
    print('Maximum certified scaled decimal coefficient error <',mp.nstr(err*mp.mpf('1.001'),5))
    path.write_text('\n'.join(lines)+'\n')
