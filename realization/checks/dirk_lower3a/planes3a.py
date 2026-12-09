"""planes3a.py: facts about special planes used in Lemma 6 of dirk/lower3, exactly over Q (own program).
JU = <z1,z2>, t z1' = a z1-g z2, (t-1) z2' = -g' z1, g = 1, g' = n(n-a), 2 <= a < n (X = 1 after scaling t).
 (P0) the recurrence gives polynomials of degree n, dim Q_1(U) = 4 for n >= a+2;  for n = a+1 U is spanned by two consecutive monomials (dim Q_1 = 3)
 (P1) (z1,z2) has no common zero other than 0        (P2) the functionals on <t^d..t^D'> that kill U are <I_2(1),...,I_(N+1)(1)>, N = D'-d-1
 (P3) phi_1, phi_2 that kill Q_2(U) with (6.1) on t^d..t^(D'+1) are 0 on t^d..t^(D'+2), for sample values of x1 != x2, be1, be2 (X = 1 included and be1*be2 = m^2 included)
 (P4) control: with x1 = x2 = 1 and be1 = be2 = m, or without (6.1), there are solutions != 0"""
from fractions import Fraction as F
import itertools, sympy as sp
def rank(M):
    M = [r[:] for r in M]; r = 0
    if not M: return 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        for i in range(r+1, len(M)):
            if M[i][c]:
                f = M[i][c]/M[r][c]; M[i] = [x-f*y for x, y in zip(M[i], M[r])]
        r += 1
        if r == len(M): break
    return r
L = 20
def J(v): return [F(0)]+[v[i]/(i+1) for i in range(L-1)]
def T(v): return [F(0)]+v[:-1]
def plane(a, n):
    z1 = [F(0)]*L; z2 = [F(0)]*L; g2 = F(n*(n-a)); z1[a] = F(1)
    for j in range(a, L-1):
        z2[j+1] = (j*z2[j]+g2*z1[j])/(j+1); z1[j+1] = z2[j+1]/(a-j-1)
        if j >= n: assert z2[j+1] == 0 == z1[j+1]
    assert z1[n] or z2[n]
    return z1, z2
def der(z): return [(i+1)*z[i+1] for i in range(L-1)]+[F(0)]
def span(B): return B
def I(m, j):                                   # m-fold integral of t^j up to 1
    r = F(1)
    for i in range(1, m+1): r /= (j+i)
    return r
def solutions(U, d, D, x1, x2, b1, b2, rel=True):
    """dimension of the space of pairs (phi_1,phi_2) on t^d..t^(D+2)"""
    Q = U+[T(u) for u in U]+[J(u) for u in U]; Q = Q+[T(u) for u in Q]+[J(u) for u in Q]; n = D+3-d; E = []
    for q in Q:
        assert not any(q[:d]) and not any(q[D+3:]); E.append(q[d:D+3]+[F(0)]*n); E.append([F(0)]*n+q[d:D+3])
    if rel:
        for j in range(d, D+2):
            e = [F(0)]*(2*n); e[j+1-d] += 1; e[j-d] -= x1; e[n+j+1-d] += F(b1)/(j+1); E.append(e)
            e = [F(0)]*(2*n); e[n+j+1-d] += 1; e[n+j-d] -= x2; e[j+1-d] += F(b2)/(j+1); E.append(e)
    return 2*n-rank(E)
t = sp.symbols('t'); bad = 0; npl = 0; tests = 0
for n in range(3, 13):
    for a in range(2, n):
        z1, z2 = plane(a, n); U = [der(z1), der(z2)]; d = a-1; D = n-1; N = D-d-1; npl += 1
        q1 = rank(U+[T(u) for u in U]+[J(u) for u in U])
        mono = any(rank(U+[[F(int(i == j)) for i in range(L)]]) == 2 for j in range(L))
        ok = q1 == (3 if n == a+1 else 4) and mono == (n == a+1)
        g = sp.gcd(sp.Poly([sp.Rational(x.numerator, x.denominator) for x in reversed(z1)], t), sp.Poly([sp.Rational(x.numerator, x.denominator) for x in reversed(z2)], t))
        ok &= len(g.terms()) == 1
        Is = [[I(m, j) for j in range(d, D+1)] for m in range(2, N+2)]
        ok &= all(sum(x*y for x, y in zip(f, u[d:D+1])) == 0 for f in Is for u in U) and (not Is or rank(Is) == N) and D-d+1-2 == N
        if N >= 1 and n <= 10:
            for x1, x2, (b1, b2) in itertools.product((1, 2, F(1, 2)), (3, 1, 0, F(-1, 3)), ((1, 4), (2, 2), (4, 4), (2, 8), (0, 3), (5, 0), (0, 0), (9, 1), (1, 1), (-1, 7))):
                if x1 != x2: tests += 1; ok &= solutions(U, d, D, F(x1), F(x2), b1, b2) == 0
        if not ok: bad += 1; print('FAILS', a, n)
print('planes 2 <= a < n <= 12: %d, (P0), (P1), (P2) or (P3) fail: %d;  systems tested for (P3), n <= 10: %d' % (npl, bad, tests))
z1, z2 = plane(2, 9); U = [der(z1), der(z2)]
print('control, a = 2, n = 9: solutions with x1 = x2 = 1, be1 = be2 = m, m = 0..6:', [solutions(U, 1, 8, F(1), F(1), m, m) for m in range(7)], ' without (6.1):', solutions(U, 1, 8, 0, 0, 0, 0, False))
