"""Own exact check [X] of growth12, Lemma 3 (and of the annihilators quoted from checks/growth11a, Section 3), X = 1 (scaling), all planes 2 <= a, a+2 <= n <= NMAX.
The plane JU = <z1,z2> is computed from its differential equations by linear algebra over Q.  Then, with d, D the lowest order and the degree of U, N = D-d-1:
 (1) U has no monomial, dim Q_1(U) = 4;  (2) functionals on t^d..t^D that kill U = <I_2..I_(N+1)>;
 (3) functionals on t^d..t^(D+2) that kill Q_2(U) = <I_2..I_(N-1)> (dimension max(N-2,0)), computed directly from Q_2(U);
 (4) no F != 0 in (3) and x != x', ka with F((t-x)(t-x')t^i) = ka F(J^2 t^i), i = d..D (Groebner basis over Q, one for each lowest index m);  control: x = x' allowed."""
import sys
from fractions import Fraction as Q
from sympy import symbols, groebner, Rational
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
def null(M, n):
    M = [r[:] for r in M]; piv = []; r = 0
    for c in range(n):
        j = next((i for i in range(r, len(M)) if M[i][c]), None)
        if j is None: continue
        M[r], M[j] = M[j], M[r]; v = M[r][c]; M[r] = [a/v for a in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]: f = M[i][c]; M[i] = [a-f*b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    out = []
    for c in range(n):
        if c in piv: continue
        v = [Q(0)]*n; v[c] = Q(1)
        for i, p in enumerate(piv): v[p] = -M[i][c]
        out.append(v)
    return out, len(piv)
rank = lambda M: null(M, len(M[0]))[1] if M else 0
L = NMAX+5
J = lambda f: [Q(0)]+[f[i]/(i+1) for i in range(L-1)]
T = lambda f: [Q(0)]+f[:-1]
def I(m, i):                      # m-fold integral of t^i up to 1
    v = Q(1)
    for j in range(1, m+1): v /= i+j
    return v
tot = sol = ctl = 0
x, y, ka, u = symbols('x y ka u'); al = symbols('a0:12')
for n in range(4, NMAX+1):
    for a in range(2, n-1):
        gg = Q(n*(n-a))           # g = 1, g' = n(n-a).  unknowns z1_0..z1_n, z2_0..z2_n
        E = []
        for i in range(n+1):
            r = [Q(0)]*(2*n+2); r[i] = Q(i-a); r[n+1+i] = Q(1); E.append(r)                                # t z1' - a z1 + z2 = 0
            r = [Q(0)]*(2*n+2); r[i] = gg; r[n+1+i] = Q(i)                                                   # (t-1) z2' + g' z1 = 0
            if i+1 <= n: r[n+1+i+1] = Q(-(i+1))
            E.append(r)
        S, _ = null(E, 2*n+2); assert len(S) == 1
        z = [S[0][:n+1], S[0][n+1:]]
        U = [[Q(i+1)*w[i+1] for i in range(n)]+[Q(0)]*(L-n) for w in z]
        d = min(min(i for i in range(L) if f[i]) for f in U); D = max(max(i for i in range(L) if f[i]) for f in U); N = D-d-1
        assert d == a-1 and D == n-1 and N >= 1 and all(f[0] == 0 for f in U)
        Q1 = U+[T(f) for f in U]+[J(f) for f in U]; Q2 = Q1+[T(f) for f in Q1]+[J(f) for f in Q1]
        assert rank(Q1) == 4 and rank(U) == 2
        assert all(rank([[f[j] for j in range(L) if j != i] for f in U]) == 2 for i in range(L)), 'monomial'
        K, _ = null([f[d:D+1] for f in U], D-d+1); P = [[I(m, i) for i in range(d, D+1)] for m in range(2, N+2)]
        assert len(K) == N == rank(P) == rank(K+P)
        assert all(not any(f[:d]) and not any(f[D+3:]) for f in Q2)
        K, _ = null([f[d:D+3] for f in Q2], D-d+3); P = [[I(m, i) for i in range(d, D+3)] for m in range(2, N)]
        assert len(K) == max(N-2, 0) and (not K or rank(P) == len(K) == rank(K+P)); tot += 1
        for m0 in range(2, N):
            co = {m: (1 if m == m0 else al[m]) for m in range(m0, N)}
            F = lambda i: sum(co[m]*Rational(I(m, i).numerator, I(m, i).denominator) for m in co)
            eq = [F(i+2)-(x+y)*F(i+1)+x*y*F(i)-ka*F(i+2)*Rational(1, (i+1)*(i+2)) for i in range(d, D+1)]; va = [al[m] for m in range(m0+1, N)]
            if groebner(eq+[u*(x-y)-1], *va, u, ka, x, y, order='grevlex').exprs != [1]: sol += 1; print('SOLUTION', n, a, m0)
            if groebner(eq, *va, ka, x, y, order='grevlex').exprs != [1]: ctl += 1
print(f'planes with n <= {NMAX}: {tot}; all exact statements (1)-(3) hold; systems (4) with a solution, x != x\': {sol}; control, x = x\' allowed: {ctl} systems with a solution')
