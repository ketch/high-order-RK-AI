"""Small fibre resultants and rational rank certificates via a residue field."""
import itertools
import sympy as S
from math import factorial
from fractions import Fraction
K=[1,-27,225,-825,1485,-1287,429]
C=S.Symbol('c')
def trim(v):
    a=list(v)
    while a and not a[-1]:a.pop()
    return a
def rank(M,p):
    a=[[int(v)%p for v in row] for row in M];pi=[];r=0
    for j in range(len(a[0])):
        i=next((i for i in range(r,len(a)) if a[i][j]),None)
        if i is None:continue
        a[i],a[r]=a[r],a[i]
        w=pow(a[r][j],-1,p);a[r]=[x*w%p for x in a[r]]
        for i,v in enumerate(a):
            if i!=r and v[j]:a[i]=[(x-v[j]*y)%p for x,y in zip(v,a[r])]
        pi.append(j);r+=1
        if r==len(a):break
    return pi,a
def compact(M,p):
    pi,r=rank(M,p)
    if len(pi)!=6:return None
    j,=set(range(7))-set(pi);n=[0]*7;n[j]=1
    for idx,v in zip(pi,r):n[idx]=-v[j]%p
    return n,pi
def cols(f,p):
    J=lambda a:[0]+[v*pow(i+2,-1,p)%p for i,v in enumerate(a)]
    T=lambda a:[0]+a
    return [(a+[0]*7)[:7] for a in (f,T(f),T(T(f)),J(f),T(J(f)),J(J(f)))]
def scale_test(f,p,report=False):
    if not (f[0] and f[-1]):return None
    rows=cols(f,p)
    ck=compact(rows,p)
    if ck is None:return None
    n,pi=ck
    F=S.Poly.from_list([x*y%p for x,y in zip(n,K)][::-1],C,modulus=p)
    # Full degree and nonzero constant keep both boundaries under specialization.
    if F.degree()!=6 or not F.nth(0):return None
    empty1=F.gcd(F.diff()).degree()==0
    A=[[rows[j][i] for j in range(6)]+[int(i==l)*K[l] for l in range(7)] for i in pi]
    piv,R=rank(A,p)
    assert piv==list(range(6))
    E=[S.Poly.from_list(r[6:][::-1],C,modulus=p) for r in R]
    H=E[0]*E[4]**2-E[1]*E[3]*E[4]+E[2]*E[3]**2
    empty2=F.gcd(H).degree()==0
    if report and empty1 and empty2:
        factor=min((g for g,_ in F.factor_list()[1]),key=lambda g:g.degree())
        assert not F.rem(factor) and F.diff().rem(factor) and H.rem(factor)
        print('[M] delete the competing scale equation in each fibre: retained scale root of',
              str(factor.as_expr()),'over',p,flush=True)
    return empty1,empty2
