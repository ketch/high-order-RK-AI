"""Q22: lower bounds over Q(w) for the multiplicities of the ten constant roots of P(w,s) = det D(w,s).
Nine bilinear forms: the eight central forms (central.py) and L + s N (the integer arrays printed by jl/q22.jl,
seed 20261213).  At a constant pair (f0, g0) (a pair killed by the eight forms for every w) put
s0 = -L(f0,g0)/N(f0,g0) and solve the nine equations for f = f0 + sum e^i f_i, g = g0 + sum e^i g_i,
s = s0 + e, order by order over Q(w) (one coordinate of f and of g fixed).  If the equations hold modulo e^m with
f0 != 0, every 5x5 minor in g of the nine forms vanishes modulo e^m (adjugate), so D(w, s0+e) kills the quintic
monomial vector of f(e) modulo e^m; that vector has a unit entry, hence det D(w, s0+e) = 0 mod e^m (adjugate again).
Thus the multiplicity of s0 as a root of P(w, .) over Q(w) is >= m."""
import sympy as sp, json, sys
from fractions import Fraction as Fr
from central import central_matrix

w = sp.symbols('w')
A = central_matrix()
E = [sp.Matrix(5, 5, lambda i, j: sum(sp.Rational(c.numerator, c.denominator) * w ** k
                                      for k, c in enumerate(A[r][i][j]))) for r in range(8)]
L = sp.Matrix([[7, 6, -8, -1, 8], [-6, 6, 4, -2, 5], [-6, 4, 7, -2, -1], [-5, 7, 6, 5, 7], [1, -5, 0, 1, -4]])
N = sp.Matrix([[-7, 6, -9, -4, -5], [3, -4, 6, 0, -9], [1, 7, -9, -1, -9], [-2, -9, -6, -3, 9], [-2, 9, -6, -6, -5]])

def bil(M, f, g):
    return sp.expand((f.T * M * g)[0, 0])

def constant_pairs():
    pairs = []
    for j in range(5):                      # f = x^(j+1): kernel in g
        Mg = sp.Matrix([[E[r][j, b] for b in range(5)] for r in range(8)])
        ns = Mg.nullspace(); assert len(ns) == 1
        g = sp.simplify(ns[0] / ns[0][0])
        assert all(sp.diff(x, w) == 0 for x in g)
        f = sp.zeros(5, 1); f[j] = 1
        pairs.append(('(x^%d, g)' % (j + 1), f, g))
    for j in range(5):                      # g = x'^(j+1): kernel in f
        Mf = sp.Matrix([[E[r][a, j] for a in range(5)] for r in range(8)])
        ns = Mf.nullspace(); assert len(ns) == 1
        f = sp.simplify(ns[0] / ns[0][0])
        assert all(sp.diff(x, w) == 0 for x in f)
        g = sp.zeros(5, 1); g[j] = 1
        pairs.append(('(f, x\'^%d)' % (j + 1), f, g))
    return pairs

def jets(f0, g0, maxorder, log):
    s0 = sp.nsimplify(-bil(L, f0, g0) / bil(N, f0, g0))
    if0 = next(i for i in range(5) if f0[i] != 0)
    ig0 = next(i for i in range(5) if g0[i] != 0)
    fs, gs = [f0], [g0]
    unk = sp.symbols('x0:8')
    forms = E + [L + s0 * N]
    order_ok = 1                              # equations hold mod e^1 at the start
    for i in range(1, maxorder):
        fi = sp.zeros(5, 1); gi = sp.zeros(5, 1)
        k = 0
        for a in range(5):
            if a != if0: fi[a] = unk[k]; k += 1
        for b in range(5):
            if b != ig0: gi[b] = unk[k]; k += 1
        eqs = []
        for r, M in enumerate(forms):
            e = bil(M, fi, g0) + bil(M, f0, gi)
            e += sum(bil(M, fs[a], gs[i - a]) for a in range(1, i))
            if r == 8:
                e += sum(bil(N, fs[a], gs[i - 1 - a]) for a in range(0, i))
            eqs.append(sp.together(e))
        sol = sp.solve(eqs, unk, dict=True)
        if not sol:
            log(f"    order {i}: no solution; equations hold modulo e^{order_ok}")
            return s0, order_ok
        sol = sol[0]
        fi = fi.subs(sol).subs({u: 0 for u in unk}); gi = gi.subs(sol).subs({u: 0 for u in unk})
        fi = fi.applyfunc(sp.cancel); gi = gi.applyfunc(sp.cancel)
        # verify all nine equations at this order exactly
        for r, M in enumerate(forms):
            e = bil(M, fi, g0) + bil(M, f0, gi) + sum(bil(M, fs[a], gs[i - a]) for a in range(1, i))
            if r == 8:
                e += sum(bil(N, fs[a], gs[i - 1 - a]) for a in range(0, i))
            assert sp.cancel(e) == 0
        fs.append(fi); gs.append(gi)
        order_ok = i + 1
    log(f"    equations hold modulo e^{order_ok} (stopped at the requested order)")
    return s0, order_ok

if __name__ == '__main__':
    out = open(sys.argv[1], 'w')
    def log(s): print(s, file=out, flush=True)
    for name, f0, g0 in constant_pairs():
        log(f"constant pair {name}: f = {list(f0)}, g = {list(g0)}")
        s0, m = jets(f0, g0, 6, log)
        log(f"  s0 = {s0}; multiplicity of s0 in P over Q(w) >= {m}")
    out.close()
