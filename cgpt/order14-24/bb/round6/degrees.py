"""Check the small degree computations in degrees.md with the actual opening formulas."""
import sympy as s
from backward import high,prim
a,b,k,r,w,c,M,Z,G,H=s.symbols('a b k r w c M Z G H')
A=sum(s.binomial(i+2,2)*a**i*b**(3-i) for i in range(4))
B=sum((i+1)*b**i*a**(4-i) for i in range(5))
coeff=lambda v:s.expand(v).coeff(a,3).coeff(b,5)
assert (coeff(a*A*B),coeff(b*A*B))==(45,85)
print('local degrees',45,85,'trace multiplier',3*(4*45+2*85))
for st in ['Ib','IIa','IIb']:
    p=[s.cancel((k**j-k**2*(6*k*k-15*k+10))/(k-1)) for j in range(5)]
    if st!='IIb':
        pp=[s.sympify(str(f).replace('^','**').replace('a','k')) for f in prim(high(st))[0]]
        if st=='IIa':assert all(s.expand(q-(i+2)*v)==0 for i,(v,q) in enumerate(zip(p,pp)))
        p=pp
    assert max(s.degree(v,k) for v in p)==s.degree(p[0],k)==s.degree(p[-1],k)==3
    assert s.degree(s.gcd(p[0],p[-1]),k)==s.degree(s.gcd(p[0],s.diff(p[0],k)),k)==0
    assert s.rem(p[-1],k**2,k)==0 and p[-1].coeff(k,2)!=0
    for j,v in enumerate(p):
        assert all(2*i+4-j>=4 for (i,) in s.Poly(v,k).monoms())
    print(st,'extreme factors',s.factor(p[0]),s.factor(p[-1]),'surface bound',24-3-1-8)
p=s.expand((M+3*G)*sum((M+Z)**i*H**(4-i) for i in range(5))).coeff(M,2).coeff(Z)
assert p==2*H**2+9*G*H
print('IIb graph bound',p,'<=',2*12+9*7,'trace bound',87*1050)
