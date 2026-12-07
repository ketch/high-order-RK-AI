"""Exact exclusion of the case I x I' with both openings geometric (NOTES.md, Section 6, case (d)).
Needs python-flint, sympy and Singular.   Run: SING=/path/to/Singular python3 -u case_I_I.py     (about one minute)
Unknown nodes c, a (left) and d, e (right, measured from t=1).  All arithmetic is over Z or Q.
"""
import flint, os, subprocess
from itertools import combinations
from sympy import symbols, Poly, expand, resultant, factor_list, cancel, Matrix, gcd
from middle_cut import (t, a, c, d, e, I01, J, Phi, PhiR, PsiR, JPhi6, F_I, _T1, _lin, _minors, _swap, clear)

swap = lambda q: expand(q.subs(_swap, simultaneous=True))
Q = lambda v: expand(42*v**4 - 84*v**3 + 56*v**2 - 14*v + 1)      # interior Lobatto polynomial
assert all(I01(t*(1-t)*Q(t)*t**k) == 0 for k in range(4))
Qac = expand(cancel((Q(a)-Q(c))/(a-c)))
ctx2 = flint.fmpz_mpoly_ctx.get(('d', 'c'), flint.Ordering.lex)
conv = lambda f: ctx2.from_dict({tuple(m): int(k) for m, k in Poly(f, d, c).terms()})
def as_int(f): return clear(f)

# om = s*kappa(s), s = 1-t.  kappa is proportional to the vector of 3x3 minors unless all of them vanish.
mins = _minors(_lin(_T1))
p = Poly(expand(sum(k*(1-t)**i for i, k in enumerate(mins))), t)
k = [p.coeff_monomial(t**i) for i in range(4)]
R0 = as_int(sum(k[i]*d**i for i in range(4)))                                  # kappa(d) = 0
al = k[3]; be = expand(k[2]+d*al); ga = expand(k[1]+d*be)                       # kappa=(s-d)(al s^2+be s+ga)
R1 = as_int(ga*d - e*(d*(d*al+be)+2*ga))                                        # membership in X1 determines e
F = as_int(F_I)

# (i) if Q(c) != 0 the minor vector is nonzero: the ideal of the minors contains Q(c).
from sympy import groebner
G = groebner([clear(q) for q in mins], a, c, order='grevlex')
assert G.contains(Q(c)) and G.contains(Qac)
print('(i) ideal of minors contains Q(c) and Q[a,c]')

# (ii) eliminate a:  Res_a(F,R0) = const * Q(c)^3 * S(c,d)
cst, fl = factor_list(resultant(Poly(F, a), Poly(R0, a)).as_expr() if hasattr(resultant(Poly(F, a), Poly(R0, a)), 'as_expr') else resultant(Poly(F, a), Poly(R0, a)))
S = [f for f, m in fl if f.has(d)]; rest = [(f, m) for f, m in fl if not f.has(d)]
assert len(S) == 1 and len(rest) == 1 and expand(rest[0][0]-Q(c)) == 0
S = S[0]; print('(ii) S has degrees', Poly(S, c, d).degree_list())

# (iii) e = N/D from R1; F(e,d)=0 becomes FeC(a,c,d)=0;  Res_a(FeC,F) = const * d^12 Q(c)^9 * U(c,d)
P1 = Poly(R1, e); D1 = P1.coeff_monomial(e); N1 = -P1.coeff_monomial(1); assert P1.degree() == 1
Fe = Poly(swap(F), e); n = Fe.degree()
FeC = expand(sum(co*N1**m[0]*D1**(n-m[0]) for m, co in Fe.terms()))
r = resultant(Poly(FeC, a), Poly(F, a)); cst, fl = factor_list(r.as_expr() if hasattr(r, 'as_expr') else r)
big = [f for f, m in fl if f.has(d) and f.has(c)]
assert len(big) == 1 and all(expand(f-d) == 0 or expand(f-Q(c)) == 0 for f, m in fl if f != big[0])
U = big[0]; print('(iii) U has degrees', Poly(U, c, d).degree_list())

# (iv) Q(c)Q(d) != 0:  S(c,d) = S(d,c) = U(c,d) = 0 has no solution
s, sw, u = conv(S), conv(swap(S)), conv(U)
T1 = s.resultant(sw, 'd'); T2 = u.resultant(s, 'd'); g = T1.gcd(T2)
print('(iv) degrees in c of T1, T2:', T1.degrees(), T2.degrees(), ' gcd:', g)
assert T1 != 0 and T2 != 0 and max(g.degrees()) == 0

# (v) Q(c) = 0, Q(d) != 0:  S(d,c) = U(d,c) = 0 (the reflected case Q(d)=0, Q(c)!=0 is the same computation)
q = conv(Q(c)); A = q.resultant(sw, 'c'); B = q.resultant(conv(swap(U)), 'c'); g = A.gcd(B)
print('(v) degrees:', A.degrees(), B.degrees(), ' gcd:', g); assert A != 0 and B != 0 and max(g.degrees()) == 0

# (vi) Q(c) = Q(d) = 0.  Then F(a,c)=0 forces a to be another root of Q; likewise e.  No om in X1 is left.
lcF = Poly(F, a).LC(); assert Poly(F, a).degree() == 3 and gcd(Poly(lcF, c), Poly(Q(c), c)).degree() == 0
Ga = groebner([Q(c), Qac], a, c, order='grevlex'); assert Ga.contains(F)
M = Matrix(4, 2, lambda i, j: I01((_T1+[JPhi6])[i]*[PhiR, PsiR][j]))
m2 = [clear(M[list(pr), :].det()) for pr in combinations(range(4), 2)]
st = lambda L: ',\n'.join(str(expand(x)).replace('**', '^') for x in L if x is not None)
prog = ('ring r=0,(a,c,e,d),dp;\nideal q=' + st([Q(c), Qac, Q(d), swap(Qac)]) + ';\nq=std(q);\nideal m=' + st(m2)
        + ';\nm=reduce(m,q);\nideal g=std(q+m);\nprint(vdim(q));print(g[1]);print(size(g));\nquit;\n')
out = subprocess.run([os.environ['SING'], '-q'], input=prog, capture_output=True, text=True, check=True).stdout.split()
print('(vi) dimension of the quotient ring, then the ideal of 2x2 minors:', out); assert out == ['144', '1', '1']
print('CASE I x I\': EMPTY')
