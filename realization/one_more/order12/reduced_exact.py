"""Exact reduced system of the branch found numerically.  Unknowns: c (node of stages 4,5), g = 1-c' (reflected node of stages 15,16),
x = reflected node 1-c11 = 1-c12.  Everything else is rational in them.  See NOTES.md, Section 5.
All formulas are written for a generic number type (Fraction, mpf, sympy, integers mod p)."""
from math import comb, factorial
from fractions import Fraction
L6=[1,-42,420,-1680,3150,-2772,924]
tL=[0]+[k*L6[k] for k in range(1,7)]           # t L6'(t), coefficients of t^0..t^6
def dfun(m,x,deg,one):
    """f -> f^(m)(x) on t^1..t^deg"""
    return [one*(factorial(k)//factorial(k-m))*x**(k-m) if k>=m else 0*one for k in range(1,deg+1)]
def dot(a,b): return sum((p*q for p,q in zip(a[1:],b[1:])),a[0]*b[0])
def lin(*terms):
    n=len(terms[0][1]); return [sum((co*v[i] for co,v in terms[1:]),terms[0][0]*terms[0][1][i]) for i in range(n)]
def mirrored(g,x,one):
    """reflected functionals (variable 1-t) z7,z8,f9 on degrees 1..6 (z7,z8: use degrees <=5), kappa' """
    r=x/g                                     # scaled so that the node is 1; scaled functional D_m = g^m d^m
    D=lambda m:[g**m*q for q in dfun(m,g,6,one)]; d=lambda m:[g**m*q for q in dfun(m,0*one,6,one)]
    lam=(1-r)/r; a=-3*(3-2*r)/(1-r)
    # w = w0 + w1*ka, v = v0+v1*ka
    w0=(3*lam+6*(1-r))/r; w1=-a
    v0=(2*w0+12*(1-r))/r; v1=(2*w1+12*(1-r))/r
    e=tL[1:]
    c0=dot(lin((one,D(3)),(lam,d(3)),(w0,d(2)),(a,D(2)),(v0,d(1))),e); c1=dot(lin((w1,d(2)),(a,d(2)),(v1,d(1))),e)
    ka=-c0/c1; w=w0+w1*ka; v=v0+v1*ka
    z7=lin((one,D(1)),(ka,d(1))); z8=lin((one,D(2)),(lam,d(2)),(w,d(1)))
    f9=lin((one,D(3)),(lam,d(3)),(w,d(2)),(a,D(2)),(a*ka,d(2)),(v,d(1)))
    return z7,z8,f9,ka,a
def solve_lin(M,rhs):
    """Gauss elimination over a field type; M list of rows (square); rhs list"""
    n=len(M); A=[list(M[i])+[rhs[i]] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda r: abs(A[r][i]) if hasattr(A[r][i],'__abs__') else (A[r][i]!=0))
        A[i],A[p]=A[p],A[i]; iv=1/A[i][i]
        A[i]=[iv*q for q in A[i]]
        for r in range(n):
            if r!=i: f=A[r][i]; A[r]=[q-f*s for q,s in zip(A[r],A[i])]
    return [A[i][n] for i in range(n)]
def det(M):
    n=len(M)
    if n==1: return M[0][0]
    s=0*M[0][0]
    for j in range(n): s=s+(-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]])
    return s
def weights_gram(one):
    """<(1-t)^j t^k>, j,k=1..5 = j! k!/(j+k+1)!"""
    return [[one*factorial(j)*factorial(k)/factorial(j+k+1) for k in range(1,6)] for j in range(1,6)]
def Jred(P,one):
    """J on T=tP_4, reduced modulo t L6'"""
    q=[P[k-1]/(k+1) for k in range(1,6)]       # coefficients of t^2..t^6
    out=[0*one]+q[:4]; top=q[4]/tL[6]
    return [out[k]-top*tL[k+1] for k in range(5)]
def system(c,g,x,one,full=False):
    z7h,z8h,f9h,kah,ah=mirrored(g,x,one); Gm=weights_gram(one)
    P13=solve_lin(Gm,z7h[:5]); P12=solve_lin(Gm,z8h[:5]); P11=solve_lin(Gm,f9h[:5])
    D=lambda m,y,P: dot(dfun(m,y,len(P),one),P); z=0*one
    ka=-D(1,c,P11)/D(1,z,P11); e=tL[1:]
    v=-(D(2,c,e)+ka*D(2,z,e))/D(1,z,e)
    e1=D(2,c,P11); e2=ka*D(2,z,P11)+v*D(1,z,P11)
    # P10: killed by D1+ka d1, D2, ka d2+v d1 ; normalized by t^5 coefficient 0 (P11 has one) or solve with extra row
    rows=[lin((one,dfun(1,c,5,one)),(ka,dfun(1,z,5,one))),dfun(2,c,5,one),lin((ka,dfun(2,z,5,one)),(v,dfun(1,z,5,one)))]
    # choose P10 with coefficient t^5 = 0, t^4 = 1
    sub=[r[:3] for r in rows]; rhs=[-r[3] for r in rows]
    p=solve_lin(sub,rhs); P10=p+[one,z]
    q=[one,z,z,z,z]
    e3=det([Jred(P10,one),P11,P12,P13,q])
    if full: return dict(P13=P13,P12=P12,P11=P11,P10=P10,ka=ka,v=v,kah=kah,e=(e1,e2,e3),f9h=f9h,z7h=z7h,z8h=z8h,ah=ah)
    return e1,e2,e3
