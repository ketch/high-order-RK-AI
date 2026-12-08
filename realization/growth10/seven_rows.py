"""seven_rows.py (exact, over Q): k = 9, seven rows without a zero-acting row, then a plane U is left (NOTES.md, Section 6).
U = <z1',z2'> with t z1' = a z1 - g z2, (t-1) z2' = -g' z1, gg' = n(n-a), 2 <= a < n <= k. A functional F on V_(k+2) kills Q_3(U) (the part of degree <= k+2) and satisfies
  F((t-x)(t-X)y) = ka F(J^2 y) for all y in V_k,   ka != 0, x != X.                              (R)
The seven rows are F, f1 = SF, f2 = (T-x)F, l = S f1, l' = S f2, lA = S l, l'A = S l' on V_k, with (Sf)(y) = f(Jy), (Tf)(y) = f(ty); f1, f2 at t^(k+2) are g1, g2, given
by two linear equations. They kill U, so they are independent iff one 7x7 determinant is not 0 (the columns are chosen so that U is determined by the other two).
The program decides for every (a,n) whether ka != 0, x != X and the determinant != 0 is possible (Groebner bases over Q). python3 seven_rows.py k [nodet]
Control (can fail): with the option nodet the determinant is not used, and solutions must appear."""
import sys
from sympy import Matrix, Rational as Q, symbols, groebner, zeros, expand
k = int(sys.argv[1]) if len(sys.argv) > 1 else 9; LEV = 3; NODET = 'nodet' in sys.argv; FROM = int(sys.argv[-1]) if len(sys.argv) > 2 and sys.argv[-1].isdigit() else 3
D = k + 2; N = D + 3
J = lambda v: [Q(0)] + [v[i]/(i + 1) for i in range(N - 1)]
t = lambda v: [Q(0)] + list(v[:N - 1])
def plane(a, n):
    # z1 = sum c_i t^i, i = a..n; second order equation from the system: (t-1)(t z1' - a z1)' = n(n-a) z1
    c = [Q(0)]*N; c[a] = Q(1)
    for i in range(a, n): c[i + 1] = c[i]*(i*(i - a) - n*(n - a))/((i + 1)*(i + 1 - a))
    chk = lambda i: (i*(i - a) - n*(n - a))*c[i] - (i + 1)*(i + 1 - a)*c[i + 1]
    assert all(chk(i) == 0 for i in range(N - 1)) and c[n] != 0
    z2 = [(a - i)*c[i] for i in range(N)]                        # g = 1
    d = lambda v: [(i + 1)*v[i + 1] for i in range(N - 1)] + [Q(0)]
    return d(c), d(z2)
def words(S, l):
    out = list(S); cur = list(S)
    for _ in range(l): cur = [f(v) for v in cur for f in (J, t)]; out += cur
    return out
x, X, ka, g1, g2, w = symbols('x X ka g1 g2 w')
from sympy import reduced, Poly
from itertools import combinations
for n in range(FROM, k + 1):
    for a in range(2, n):
        U = plane(a, n); assert all(v[0] == 0 and not any(v[k + 1:]) for v in U)
        dims = [Matrix(words(U, l)).rank() for l in (0, 1, 2, 3)]
        if dims[1] != 4: print('a=%d n=%d dim Q_1(U) = %d, not of the form needed' % (a, n, dims[1])); continue
        QQ = Matrix(words(U, LEV)); R = QQ.rref()[0][:QQ.rank(), :]
        hi = R[:, D + 1:]; comb = hi.T.nullspace(); W = Matrix([list((v.T*R)[0, :D + 1]) for v in comb])
        F = W[:, 1:].nullspace(); m = len(F); xs = symbols('x0:%d' % m); f = [0] + [expand(sum(y*v[j] for y, v in zip(xs, F))) for j in range(D)]
        eq = [expand(f[j + 2]*(1 - ka/((j + 1)*(j + 2))) - (x + X)*f[j + 1] + x*X*f[j]) for j in range(1, k + 1)]
        S = lambda h: [0] + [h[j + 1]/(j + 1) for j in range(1, len(h) - 1)]
        f1 = S(f) + [g1]; f2 = [0] + [f[j + 1] - x*f[j] for j in range(1, D)] + [g2]                 # f2 is scaled by ka
        eq += [(D + 1)*g1 - D*x*f1[D - 1] - g2, D*g2 - D*X*f2[D - 1] - ka*g1]
        l, l2 = S(f1), S(f2); rows = [f, f1, f2, l, l2, S(l), S(l2)]
        pq = next(c for c in combinations(range(1, k + 1), 2) if U[0][c[0]]*U[1][c[1]] != U[0][c[1]]*U[1][c[0]])
        cols = [j for j in range(1, k + 1) if j not in pq]
        M = [[expand(r[j]) for j in cols] for r in rows]; ans = []
        for j in range(1, k + 1):
            gens = xs + (g1, g2, x, X, ka)
            base = [expand(e) for e in eq + f[1:j] + [f[j] - 1] if expand(e) != 0]
            G = groebner(base + [w*ka*(x - X) - 1], w, *gens, order='grevlex')
            if G.exprs == [1]: continue
            if NODET: ans.append(j); continue
            red = lambda e: G.reduce(expand(e))[1]
            # determinant modulo the ideal, by expansion over subsets of columns
            val = {(): 1}; A = [[red(e) for e in r] for r in M]
            for r in A:
                new = {}
                for c, v in val.items():
                    for i, e in enumerate(r):
                        if e != 0 and i not in c:
                            cc = tuple(sorted(c + (i,))); sign = (-1)**sum(1 for b in c if b > i); new[cc] = new.get(cc, 0) + sign*v*e
                val = {c: q for c, v in new.items() for q in [red(v)] if q != 0}
            det = val.get(tuple(range(7)), 0)
            if det == 0: continue
            y = symbols('y'); H = groebner(list(G.exprs) + [y*det - 1], y, w, *gens, order='grevlex')
            if H.exprs != [1]: ans.append((j, [str(e) for e in H.exprs][:12]))
        print('a=%d n=%d dim U,Q1,Q2,Q3 = %s  dim of functionals %d  ->' % (a, n, dims, m), 'none' if not ans else 'SOLUTIONS ' + str(ans)[:400], flush=True)
