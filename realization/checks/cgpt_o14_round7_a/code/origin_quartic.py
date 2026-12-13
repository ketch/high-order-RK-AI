"""Exact check [X] of the 'second scaling at X = 0' data of the round-7 README from its own moment formula:
central values A_j, s = p+9, beta = -7(p+1), A_m = 0 at k*, simple derivative in k, the three central equations,
and the quartic in d (compared with the README's coefficient lists up to a scalar)."""
import sympy as sp
from readme_moments import moments
k, X, d, t, H = sp.symbols('k X d t H')
n = moments(k, X)
a = [None] + [sp.factor(sp.cancel(n[j] / X ** min(2, j - 1))) for j in range(1, 7)]
README = {4: [9324, 10152, -25020, 3240, 3600], 5: [13824, 15552, -36720, 5184, 4752]}
out = {}
for p, ks in [(4, sp.Rational(5, 3)), (5, sp.Rational(3, 2))]:
    m = 9 - p
    A = [None] + [sp.simplify(a[j].subs(X, 0).subs(k, ks)) for j in range(1, 7)]
    dAm = sp.simplify(sp.diff(a[m].subs(X, 0), k).subs(k, ks))
    print('p', p, 'k*', ks, 'A_j', A[1:], 'A_m', A[m], "d/dk a_m(k,0) at k*", dAm)
    assert A[m] == 0 and all(A[j] != 0 for j in range(1, 7) if j != m) and dAm != 0
    e1 = (12 - 6 * d) * t - 3 * (p + 5) * d - 3 * (p - 3) * A[3] / A[1]
    e2 = ((p + 1) * d - 2 * t) * H + 5 * (p - 1) * A[1]
    e3 = 2 * d * t * H + 2 * ((p + 6) * d - 3 * t) * A[1] + 4 * (p - 2) * A[2]
    tt = sp.solve(e1, t)[0]
    HH = sp.solve(e2.subs(t, tt), H)[0]
    q = sp.Poly(sp.numer(sp.together(e3.subs({t: tt, H: HH}))), d)
    c = q.all_coeffs()[::-1]
    ratio = [sp.nsimplify(ci / ri) for ci, ri in zip(c, README[p])]
    print('  quartic (ascending)', c, 'ratio to README', set(ratio))
    assert len(set(ratio)) == 1 and len(c) == 5
    assert sp.gcd(q, q.diff(d)).degree() == 0, 'not squarefree'
    out[p] = dict(A=A, t=tt, H=HH, quartic=q)
