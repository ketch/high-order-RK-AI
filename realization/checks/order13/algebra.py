"""Independent exact check of the algebra in realization/order13/PROOF.md.  Run: python3 algebra.py
Everything is over Q.  Uses the variable t on [0,1] and x, x' = X, Y; nothing is imported from order13/."""
from sympy import (symbols, Poly, Rational as R, QQ, Matrix, expand, diff, gcdex, factorint, resultant,
                   symmetric_poly, groebner, cancel, together, fraction, div, S as Sone)
from fractions import Fraction
t, X, Y, a, c, S, q, s = symbols('t X Y a c S q s')

def I01(f):                       # <f> = int_0^1 f dt, from the monomials
    return expand(sum(co*R(1, m[0]+1) for m, co in Poly(expand(f), t).terms()))
def J(f):
    return expand(sum(co*t**(m[0]+1)*R(1, m[0]+1) for m, co in Poly(expand(f), t).terms()))
def Js(f):
    g = J(f); return expand(g.subs(t, 1)-g)

th, sg = t*(t-X), (1-t)*(t-Y)
T0 = symbols('T0:3'); T = sum(T0[i]*t**i for i in range(3))

# --- Section 2: the polynomials really satisfy the conditions, and nothing else does (dimension count) ---
G = expand(th**2*T); H = diff(G, t)
assert H.subs(t, 0) == 0 and expand(H.subs(t, X)) == 0 and expand(J(H)-G) == 0
# general H in P_5 with H(0)=H(x)=JH(x)=0: 3 parameters for x != 0
h_ = symbols('h1:6'); Hg = sum(h_[i]*t**(i+1) for i in range(5))
M = Matrix([[e.coeff(v) for v in h_] for e in (expand(Hg.subs(t, X)), expand(J(Hg).subs(t, X)))])
print('minor for H (nonzero iff x != 0):', M[:, :2].det().factor())
Sg = expand(sg**3); om = diff(Sg, t, 2)
for f in (om, Js(om), Js(Js(om))):
    assert expand(f.subs(t, 1)) == 0 and expand(f.subs(t, Y)) == 0
assert expand(Js(Js(om))-Sg) == 0
w_ = symbols('w0:5'); omg = sum(w_[i]*t**i for i in range(5))
eqs = [expand(f.subs(t, p)) for f, p in ((omg, 1), (omg, Y), (Js(omg), Y), (Js(Js(omg)), Y))]
M = Matrix([[e.coeff(v) for v in w_] for e in eqs])
minors = [M.extract(list(range(4)), [j for j in range(5) if j != k]).det().factor() for k in range(5)]
print('4x4 minors for omega:', minors)

# --- Section 3 with operators applied literally (no integration by parts by hand) ---
e1, e2, e3 = I01(om*J(J(H))), I01(om*J(J(J(H)))), I01(t*om*J(J(H)))
w2 = expand(sg**2*th**2*T); ds = diff(sg, t)
assert expand(e1 + 3*I01(w2*ds)) == 0
assert expand(e2 - I01(w2*sg)) == 0
assert expand(e3 + I01(w2*(3*t*ds - sg))) == 0
D = Matrix([[Poly(r, t).coeff_monomial(t**k) for k in range(3)] for r in (ds, sg, expand(t*ds))]).det().factor()
print('det of sigma, sigma\', t sigma\':', D)

# --- Section 4: the three equations ---
z = diff(expand(th**3), t, 2)
E1 = I01(om*J(J(J(J(z)))))
assert expand(E1 - I01(sg**3*th**3)) == 0
mu = [I01(sg**2*th**2*t**k) for k in range(5)]
E3 = expand(Matrix(3, 3, lambda i, j: mu[i+j]).det())
Gram = Matrix(6, 6, lambda i, j: R(1, (i+j+2)*(i+j+3)))       # <t(1-t)t^(i+j)>
assert Gram.det() != 0
Gi = Gram.inv()
E2 = expand(sum(Gi[i, j]*X**i*Y**j for i in range(6) for j in range(6)))

def to_Sq(E):                     # substitute x=(1+a)/2 etc., write as polynomial in S=(a+c)^2, q=ac
    P = Poly(expand(E.subs({X: (1+a)/2, Y: (1+c)/2}, simultaneous=True)), a, c)
    out, dmax = 0, P.total_degree()
    while not P.is_zero:          # leading term a^i c^j, i>=j, under lex: (a+c)^(i-j) (ac)^j
        (i, j), co = P.terms('lex')[0]
        assert i >= j and (i-j) % 2 == 0
        out += co*S**((i-j)//2)*q**j
        P = P - Poly(co*(a+c)**(i-j)*(a*c)**j, a, c)
    return Poly(out, S, q)
F = [to_Sq(E) for E in (E1, E2, E3)]
claimed = [5+13*(11*S*q+3*S+33*q**3+11*q**2+3*q),
 13*(165*S**2*q-990*S*q**3+1089*q**5)+(165*S**2-10890*S*q**2+29205*q**4)-2970*S*q+21450*q**3-150*S+6690*q**2+825*q+25,
 13*(121*S**3+1089*S**2*q**2-5445*S*q**4+11979*q**6)-13*(242*S**2*q+7260*S*q**3-21054*q**5)
 +(-935*S**2-28446*S*q**2+200013*q**4)-1980*S*q+75108*q**3+55*S+14905*q**2+1430*q+75]
P = []
for k in range(3):
    C = Poly(claimed[k], S, q)
    r = F[k].coeff_monomial(1)/C.coeff_monomial(1)
    assert r != 0 and (F[k]-r*C).is_zero, k
    print('E%d agrees with the printed form; factor' % (k+1), r); P.append(C)

# --- certificate over Q: eliminate S by (E1), then Bezout identity in Q[q] ---
D1 = Poly(13*(11*q+3), q); N1 = Poly(-(5+13*(33*q**3+11*q**2+3*q)), q)          # D1*S = N1
assert N1.eval(R(-3, 11)) != 0                                                  # so D1 != 0 at a solution
def elim(Q):
    d = Q.degree(S); r = Poly(0, q)
    for (i, j), co in Q.terms():
        r += Poly(co*q**j, q)*N1**i*D1**(d-i)
    return r.primitive()[1]
p2, p3 = elim(P[1]), elim(P[2])
u, v, g = gcdex(p2, p3)
assert g == Poly(1, q, domain=QQ) and (u*p2+v*p3-1).is_zero
print('degrees after eliminating S:', p2.degree(), p3.degree(), '; U p2 + V p3 = 1 verified over Q, deg U, V =', u.degree(), v.degree())
print('resultant:', {k: e for k, e in factorint(abs(resultant(p2, p3))).items()})
gb = groebner([f.as_expr() for f in P], S, q, order='grevlex', domain=QQ)
print('Groebner basis over Q in (S,q):', gb.exprs)
assert gb.exprs == [1]

# --- 13-adic argument: residues and Newton-type inequalities by enumeration of all monomials ---
v13 = lambda n: 0 if n % 13 else 1+v13(n//13)
terms = [[(i, j, v13(int(co)), int(co)) for (i, j), co in Q.terms()] for Q in P]
def minset(k, A, B):
    vals = [(vv+i*A+j*B, i, j) for i, j, vv, _ in terms[k]]
    m = min(vals)[0]; return m, [(i, j) for x_, i, j in vals if x_ == m]
# points (A,B) = (v(S),v(q)), both finite, where each equation attains its minimum at least twice; exact enumeration
# of candidate vertices and edges.  A common zero needs (A,B) in all three tropical curves.
from itertools import combinations
def lines(k):
    L = set()
    for (i, j, e, _), (i2, j2, e2, _) in combinations(terms[k], 2):
        L.add((i-i2, j-j2, e-e2))
    return L
inf = 10**6
cands = set()
Ls = [lines(k) for k in range(3)]
for L, Mx in ((Ls[0], Ls[1]), (Ls[0], Ls[2]), (Ls[1], Ls[2])):
    for (a1, b1, c1) in L:
        for (a2, b2, c2) in Mx:
            d = a1*b2-a2*b1
            if d: cands.add((Fraction(-c1*b2+c2*b1, d), Fraction(-a1*c2+a2*c1, d)))
good = [(A, B) for A, B in cands if all(len(minset(k, A, B)[1]) >= 2 for k in range(3))]
print('common points of the three 13-adic tropical curves (isolated or vertices):', [(str(A), str(B)) for A, B in sorted(good)])
for A, B in sorted(good):
    for k in range(3): print('   ', (str(A), str(B)), 'E%d' % (k+1), str(minset(k, A, B)[0]), minset(k, A, B)[1])
