"""planes10.py NMIN NMAX [nodet] : own version of the computation of Section 6 (k = 9), exact over Q.
Plane U = <z1',z2'>, JU = <z1,z2>: t z1' = a z1 - g z2, (t-1) z2' = -g' z1, gg' = n(n-a); z1, z2 found here as the polynomial solutions of degree n by
linear algebra (not by the recursion of seven_rows.py).   Unknown: F in (V_12)^*, F = 0 on Q_3(U), and sg = x+x', pi = xx', ka with
  F_(j+2) (1 - ka/((j+1)(j+2))) - sg F_(j+1) + pi F_j = 0, j = 1..10      (6.1), F_j = F(t^j).
The seven rows span the same space as F, SF, TF, S^2F, STF, S^3F, S^2TF on V_9 (SF = F(J.), TF = F(t.)), so their determinant on a complement of U is a form of
degree 7 in F alone.  Wanted: a solution with ka != 0, sg^2 != 4 pi, determinant != 0. NMAX = 10 includes deg U = 9, which the notes exclude by 'deg U <= 8'."""
import sys
from sympy import Matrix, Rational as Q, symbols, groebner, Poly, QQ, zeros
NMIN, NMAX = int(sys.argv[1]), int(sys.argv[2]); NODET = 'nodet' in sys.argv; K, D = 9, 12
def polys(a, n):
    # unknown coefficients of z1, z2 (degree <= n, order >= 1), g = 1, g' = n(n-a)
    gp = Q(n*(n - a)); m = n + 1; M = zeros(2*(m + 1), 2*m)
    for i in range(m):
        M[i, i] += i - a; M[i, m + i] += 1                              # t z1' - a z1 + z2
        M[m + 1 + i, m + i] += i                                        # t z2' - z2' + g' z1
        if i: M[m + 1 + i - 1, m + i] -= i
        M[m + 1 + i, i] += gp
    S = [v for v in (M.col_join(Matrix([[int(j == 0) for j in range(2*m)], [int(j == m) for j in range(2*m)]]))).nullspace()]
    assert len(S) == 1; v = S[0]; return [v[i] for i in range(m)], [v[m + i] for i in range(m)]
def pad(v, N=17): return list(v) + [Q(0)]*(N - len(v))
J = lambda v: pad([Q(0)] + [v[i]/(i + 1) for i in range(len(v) - 1)]); T = lambda v: pad([Q(0)] + v[:-1])
d = lambda v: [i*v[i] for i in range(1, len(v))]
sg, pi, ka, w, y = symbols('sg pi ka w y')
for n in range(NMIN, NMAX + 1):
    for a in range(2, n):
        z1, z2 = polys(a, n); U = [pad(d(z1)), pad(d(z2))]; L = [U]
        for _ in range(3): L.append(L[-1] + [f(v) for v in L[-1] for f in (J, T)])
        dim = [Matrix(S).rank() for S in L]; deg = max(i for v in U for i in range(17) if v[i])
        if dim[1] != 4: print('a=%d n=%d dim Q_1(U) = %d: monomial plane' % (a, n, dim[1])); continue
        B = Matrix(L[3]).rref()[0][:dim[3], :]; top = max(i for i in range(17) if any(B[r, i] != 0 for r in range(dim[3])))
        if top > D: hi = B[:, D + 1:].T.nullspace(); B = Matrix([list((c.T*B)[0, :]) for c in hi]) if hi else zeros(0, 17)   # part of degree <= 12
        NS = B[:, 1:D + 1].nullspace() if B.rows else [Matrix([int(i == j) for i in range(D)]) for j in range(D)]
        m = len(NS); X = symbols('x0:%d' % m); F = [0] + [sum(X[i]*NS[i][j] for i in range(m)) for j in range(D)]
        eqs = [F[j + 2]*(1 - ka/Q((j + 1)*(j + 2))) - sg*F[j + 1] + pi*F[j] for j in range(1, K + 2)]
        Sf = lambda f: [0] + [f[j + 1]/Q(j + 1) for j in range(1, len(f) - 1)]; Tf = lambda f: [0] + [f[j + 1] for j in range(1, len(f) - 1)]
        rows = [F, Sf(F), Tf(F), Sf(Sf(F)), Sf(Tf(F)), Sf(Sf(Sf(F))), Sf(Sf(Tf(F)))]
        UM = Matrix([u[1:K + 1] for u in U]); pv = UM.rref()[1]; cols = [j for j in range(K) if j not in pv]
        found = []
        for i in range(m):
            sub = {X[j]: 0 for j in range(i)}; sub[X[i]] = 1; gens = X[i + 1:] + (sg, pi, ka)
            E = [Poly(e.subs(sub).expand(), *gens, domain=QQ).as_expr() for e in eqs if e != 0]; E = [e for e in E if e != 0]
            G = groebner(E + [w*ka*(sg**2 - 4*pi) - 1], w, *gens, order='grevlex', domain=QQ)
            if G.exprs == [1]: continue
            if NODET: found.append((i, 'solutions without the condition on the rows')); continue
            R = [[(G.reduce((r[j + 1]).subs(sub).expand())[1] if r[j + 1] != 0 else 0) for j in cols] for r in rows]
            # Laplace expansion row by row, reduced modulo the ideal
            cur = {0: 1}
            for r in R:
                nx = {}
                for S, v in cur.items():
                    for q in range(7):
                        if not S >> q & 1 and r[q] != 0: nx[S | 1 << q] = nx.get(S | 1 << q, 0) + (-1)**bin(S >> q).count('1')*v*r[q]
                cur = {S: v for S, v in ((S, G.reduce(v.expand() if hasattr(v, 'expand') else v)[1]) for S, v in nx.items()) if v != 0}
            det = cur.get(127, 0)
            if det == 0: continue
            H = groebner(list(G.exprs) + [y*det - 1], y, w, *gens, order='grevlex', domain=QQ)
            if H.exprs != [1]: found.append((i, [str(e) for e in H.exprs if not e.has(w) and not e.has(y)][:8]))
        print('a=%d n=%d deg U=%d dim U,Q1,Q2,Q3 = %s, functionals %d ->' % (a, n, deg, dim, m), found if found else 'none', flush=True)
