"""Independent exact check of Sections 4 and 5 of PROOF_H0.md and of their analogue at order 8.   Run: python3 last_step.py   (about 10 s; sympy for exact matrices only)
Method: work in B = Q[x,x']/(pi(x),pi(x')), where a polynomial in x, x' becomes a matrix (companion matrices, Kronecker product); it vanishes at some
pair of roots iff the determinant is 0.  No Groebner basis, no resultant, variable t on [0,1] throughout (the author uses y = 2t-1).
General weight (1-t)^m on [0,1], m >= 0: m = 0 is the question of the proof.  m > 0 is used only for the validation in step 3."""
from fractions import Fraction as Fr
from math import factorial
import sympy as sp
def mom(k,m,e=0): return Fr(factorial(k)*factorial(m+e),factorial(k+m+e+1))        # int t^k (1-t)^(m+e)
def solve(M,r):
    n=len(M); M=[list(a)+[b] for a,b in zip(M,r)]
    for i in range(n):
        k=next(k for k in range(i,n) if M[k][i]); M[i],M[k]=M[k],M[i]; M[i]=[z/M[i][i] for z in M[i]]
        for k in range(n):
            if k!=i and M[k][i]: f=M[k][i]; M[k]=[a-f*b for a,b in zip(M[k],M[i])]
    return [a[-1] for a in M]
def orth(d,m):      # monic pi of degree d orthogonal to P_{d-1} for the weight t(1-t)(1-t)^m; coefficients from degree 0
    return solve([[mom(i+j+1,m,1) for j in range(d)] for i in range(d)],[-mom(i+d+1,m,1) for i in range(d)])+[Fr(1)]
def run(q,m=0,verbose=True):
    d=q-1; pi=orth(d,m)
    comp=sp.zeros(d,d)
    for i in range(d):
        comp[i,d-1]=-sp.Rational(pi[i].numerator,pi[i].denominator)
        if i: comp[i,i-1]=1
    R=lambda z: sp.Rational(z.numerator,z.denominator)
    xp=comp; I=sp.eye(d); powp=[I]
    for i in range(d+3): powp.append(powp[-1]*xp)
    # Q(t) = pi(t)/(t-x') : coefficient of t^k is sum_{i>k} pi_i x'^(i-k-1)
    Q=[sum((R(pi[i])*powp[i-k-1] for i in range(k+1,d+1)),sp.zeros(d,d)) for k in range(d)]
    # (9): < t (1-t) Q s > = const s(x') for s in P_d, const invertible
    val=[sum((R(mom(k+i+1,m,1))*Q[k] for k in range(d)),sp.zeros(d,d)) for i in range(d+1)]
    assert val[0].det()!=0 and all(val[i]==val[0]*powp[i] for i in range(d+1))
    # end polynomial: < t pi om > = const om(1), om in P_(q-1), const != 0, i.e. e has the polynomial const t pi(t)  (pi = L_q'/lc for m = 0)
    if m==0:
        E=[sum(pi[k]*mom(k+i+1,0) for k in range(d+1)) for i in range(q)]; assert E[0] and all(z==E[0] for z in E)
        t=sp.symbols('t'); L=sp.Poly(sp.diff(sp.expand(sp.legendre(q,2*t-1)),t),t).monic().all_coeffs()[::-1]; assert L==[R(z) for z in pi]
    # (10): int_0^x t Q dt = sum_k Q_k x^(k+2)/(k+2), as a matrix on Q[x]/(pi) (x) Q[x']/(pi)
    G=sp.zeros(d*d,d*d)
    for k in range(d): G+=sp.kronecker_product(comp**(k+2),Q[k])/(k+2)
    N=G.det(); assert N!=0
    # x = x' is included in G; the equation V X = 0, Om(x) = 0, excludes it as well
    f=sp.factorint(abs(N.p)); g=sp.factorint(N.q)
    if verbose: print(f'q={q} m={m}: norm of the integral over all pairs of roots: numerator {f}, denominator {g}')
    return N
def vals(N,l): return sp.multiplicity(l,N.p)-sp.multiplicity(l,N.q)
print('1. order 12 (q=6)'); N=run(6); assert vals(N,5)==-25; print('   5-adic valuation of the product of 25 factors: -25, as the proof says (-1 for each pair)')
def diagonal(q):
    pi=orth(q-1,0); d=q-1; R=lambda z: sp.Rational(z.numerator,z.denominator); C=sp.zeros(d,d)
    for i in range(d):
        C[i,d-1]=-R(pi[i])
        if i: C[i,i-1]=1
    G=sp.zeros(d,d)
    for k in range(d): G+=C**(k+2)/(k+2)*sum((R(pi[i])*C**(i-k-1) for i in range(k+1,d+1)),sp.zeros(d,d))
    N=G.det(); return N
D=diagonal(6); print('   part of the product from the 5 pairs x = x\' (excluded already by V X = 0): numerator',sp.factorint(abs(D.p)),'; from the 20 pairs x != x\':',sp.factorint(abs((N/D).p)))
D8=diagonal(4); print('   the same at order 8, pairs x = x\':',sp.factorint(abs(D8.p)))
print('2. order 8 (q=4)');  N=run(4); assert vals(N,3)==-9;  print('   3-adic valuation of the product of  9 factors:  -9')
print('3. validation: order-8 conditions with the weight (1-t)^m/m!, 10 stages.  ../order8 has tableaux over F_79 (m=2), F_1613 (m=3), F_23 (m=4).')
print('   If the argument is right, these primes must divide the norm for that m:')
for m,P in ((2,79),(3,1613),(4,23)):
    N=run(4,m); assert vals(N,P)>0; print(f'   m={m}: {P} divides the norm; 17m^3-5m^2-680m-1600 =',17*m**3-5*m**2-680*m-1600, sp.factorint(abs(17*m**3-5*m**2-680*m-1600)))
print('4. order 10 (q=5), where the node x is not determined in this way (for information):'); run(5)
# small numbers in Section 3
d2=lambda f:2*f(1)-6*f(2)+4*f(3)
assert d2(lambda k:Fr(1,(k+1)*(k+2)))==Fr(1,30) and d2(lambda k:Fr(k))==2
r=sp.symbols('r'); q_=2*r**2-6*r+5
assert sp.expand(30*(r*sp.Rational(1,12)-r**2*sp.Rational(1,10)+r**3*sp.Rational(1,30))-r*q_/2)==0
S=sp.Rational
b1=S(1,6)-3*r/10+2*r**2/15; b2=S(1,3)-r/2+r**2/5
assert sp.rem(b1-b2,q_,r)==0 and sp.expand(sp.rem(b2,q_,r)-(r/10-S(1,6)))==0 and q_.subs(r,S(5,3))==S(5,9) and sp.discriminant(q_,r)==-4
# the same with the moments 0,1,2 (no end column; extension in CHECK_H0.md)
e2=lambda f:f(0)-4*f(1)+3*f(2)
assert e2(lambda k:Fr(1,k+1))==0 and e2(lambda k:Fr(1))==0 and e2(lambda k:Fr(1,(k+1)*(k+2)))==Fr(1,12) and e2(lambda k:Fr(k))==2
w3=sp.expand(sum(a*r**k*S(1,(k+1)*(k+2)*(k+3)) for k,a in ((0,1),(1,-4),(2,3)))); Q3=3*r**2-10*r+10; assert sp.expand(60*w3-Q3)==0 and sp.discriminant(Q3,r)==-20
g1=sum(a*r**k*S(1,(k+2)*(k+3)) for k,a in ((0,1),(1,-4),(2,3))); g2=sum(a*r**k*S(1,(k+1)*(k+2)) for k,a in ((0,1),(1,-4),(2,3)))
assert sp.rem(g1-g2,Q3,r)==0 and sp.expand(sp.rem(g2,Q3,r)-(r/6-S(1,3)))==0 and Q3.subs(r,2)==2
print('5. constants of Section 3, and of the shifted version: correct')
