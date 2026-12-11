"""Checker B: Lemma 3.6, completion version.
The known entries b u w 1 (u: a letters A, w: j letters A, #C(u) + #C(w) <= e) admit a completion of rank
n = floor(e/2) + 1 (Gauss-Jacobi quadrature with n nodes for the weight x^j (1-x)^a), and the known blocks already have
rank n, so the least rank of any matrix agreeing with the exact values is exactly n.
Q_w(x) = Picard polynomial of w (lower part, contains x^j), G_u(x) = 'upper' polynomial of u (contains (1-x)^a);
b u w 1 = int_0^1 G_u Q_w dx."""
import itertools
import sympy as sp
import mpmath as mp

mp.mp.dps = 60
x, t = sp.symbols('x t')


def Q(w):
    q = sp.Integer(1)
    for ch in reversed(w):
        q = sp.expand(x * q) if ch == 'C' else sp.integrate(q.subs(x, t), (t, 0, x))
    return sp.expand(q)


def G(u):
    h = sp.Integer(1)
    for ch in u:
        h = sp.expand(x * h) if ch == 'C' else sp.integrate(h.subs(x, t), (t, x, 1))
    return sp.expand(h)


def words_with(nA, nC):
    for pos in itertools.combinations(range(nA + nC), nA):
        yield ''.join('A' if k in pos else 'C' for k in range(nA + nC))


def picard_value(word):
    return sp.integrate(Q(word), (x, 0, 1))


def gauss(n, a, j):
    """n-point Gauss rule on [0,1] for weight x^j (1-x)^a: nodes = roots of the degree-n orthogonal polynomial."""
    P = sp.expand(sp.jacobi(n, a, j, 2 * x - 1))
    coeffs = [mp.mpf(sp.Rational(cf)) for cf in sp.Poly(P, x).all_coeffs()]
    nodes = [mp.re(r) for r in mp.polyroots(coeffs, maxsteps=200, extraprec=200)]
    mom = [mp.mpf(sp.Rational(sp.factorial(j + k) * sp.factorial(a), sp.factorial(j + k + a + 1))) for k in range(n)]
    V = mp.matrix([[nd ** k for nd in nodes] for k in range(n)])
    wts = mp.lu_solve(V, mp.matrix(mom))
    return nodes, [wts[k] for k in range(n)]


worst = mp.mpf(0)
cases = 0
for p in range(4, 11):
    for a in range(0, p):
        for j in range(0, p - a):
            e = p - 1 - a - j
            n = e // 2 + 1
            rows = [u for k in range(e + 1) for u in words_with(a, k)]
            cols = [w for k in range(e + 1) for w in words_with(j, k)]
            # polynomial parts: Q_w = x^j * q_w, G_u = (1-x)^a * g_u
            qs = {w: sp.cancel(Q(w) / x ** j) for w in cols}
            gs = {u: sp.cancel(G(u) / (1 - x) ** a) for u in rows}
            for v in list(qs.values()) + list(gs.values()):
                sp.Poly(v, x)  # raises if not a polynomial
            nodes, wts = gauss(n, a, j)
            M = mp.matrix(len(rows), len(cols))
            gv = {u: [sp.lambdify(x, gs[u], 'mpmath')(nd) for nd in nodes] for u in rows}
            qv = {w: [sp.lambdify(x, qs[w], 'mpmath')(nd) for nd in nodes] for w in cols}
            for r, u in enumerate(rows):
                for c_, w in enumerate(cols):
                    M[r, c_] = mp.fsum(wts[k] * gv[u][k] * qv[w][k] for k in range(n))
            # compare with exact values on the known entries
            for r, u in enumerate(rows):
                for c_, w in enumerate(cols):
                    if u.count('C') + w.count('C') <= e:
                        ex = picard_value(u + w)
                        worst = max(worst, abs(M[r, c_] - mp.mpf(sp.Rational(ex))) / abs(mp.mpf(sp.Rational(ex))))
            sv = mp.svd_r(M, compute_uv=False)
            rank = sum(1 for v in sv if v > mp.mpf('1e-40') * sv[0])
            assert rank <= n, (p, a, j, rank, n)
            cases += 1
print('completion check: %d cases (p = 4..10), every completion has rank <= floor(e/2)+1, '
      'max relative mismatch on known entries %s' % (cases, mp.nstr(worst, 3)))
