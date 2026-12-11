"""Checker A: test of the author's gen_gform.build at p = 6, 7, 8 (the author's test covers only (5, 5)).
gen_gform is built over QQ instead of GF(P) (by replacing the name GF in its module), and every equation is
evaluated at stored numerical methods (60 digits) with g = beta^(-1) computed by checker A's own code (indep.py:
own trees, cuts and least-squares beta).  Expected: all equations vanish to about 1e-50; with a_(s,s-1) changed by
1/7 (g kept) they do not.
Usage: python3 gform_qq.py"""
import sys, os
import mpmath as mp
sys.path.insert(0, os.path.expanduser('~/rk_chk_eff_a'))
sys.path.insert(0, os.path.expanduser('~/rk_chk_eff_a/eo/eff2run'))  # copy of eff2 without struct.py (it shadows the stdlib module)
import indep
import gen_gform
from sympy.polys.domains import QQ
gen_gform.GF = lambda P: QQ
from trees import trees_of_order
from gen_ms import is_caterpillar

mp.mp.dps = 60
M = os.path.expanduser('~/rk_chk_eff_a/eo/methods/')


def my_beta_g(A, b, p, cat):
    keep = indep.is_cat if cat else (lambda t: True)
    s = len(b)
    T = {n: [t for t in indep.trees(n) if keep(t)] for n in range(1, p + 1)}
    phi = {}
    def Phi(t):
        if t not in phi:
            v = [mp.mpf(1)] * s
            for c in t:
                pc = Phi(c)
                w = [mp.fsum(A[i][j] * pc[j] for j in range(i)) for i in range(s)]
                v = [v[i] * w[i] for i in range(s)]
            phi[t] = v
        return phi[t]
    alpha = {t: mp.fsum(b[i] * Phi(t)[i] for i in range(s)) for n in T for t in T[n]}
    e = {t: mp.mpf(1) / indep.gamma(t) for n in T for t in T[n]}
    beta = {t: mp.mpf(0) for n in T for t in T[n]}
    F = lambda t: indep.prod(alpha, beta, t) - indep.prod(beta, e, t)
    worst = mp.mpf(0)
    for n in range(3, p + 1):
        rows, cols = T[n], T[n - 1]
        F0 = [F(t) for t in rows]
        J = mp.matrix(len(rows), len(cols))
        for k, u in enumerate(cols):
            beta[u] = mp.mpf(1)
            for r, t in enumerate(rows):
                J[r, k] = F(t) - F0[r]
            beta[u] = mp.mpf(0)
        x, res = mp.qr_solve(J, mp.matrix([-v for v in F0]))
        for k, u in enumerate(cols):
            beta[u] = x[k]
        worst = max(worst, res)
    g = {}
    for t in [t for n in range(1, p + 1) for t in T[n]]:
        g[t] = mp.mpf(0)
        g[t] = -indep.prod(beta, g, t)
    return g, worst


def run(fname, s, p, d1, cat, stab=True):
    A, b, _ = indep.read(M + fname)
    assert len(b) == s
    g, worst = my_beta_g(A, b, p, cat)
    names, eqs, _ = gen_gform.build(s, p, d1=d1, stab=stab, lin=cat)
    R = eqs[0].ring
    keep = (lambda t: is_caterpillar(t)) if cat else (lambda t: True)
    trees = [t for n in range(1, p + 1) for t in trees_of_order(n) if keep(t)]
    gtrees = [t for t in trees if 2 <= indep.order(t) <= p - 1]
    if d1:
        gtrees = [t for t in gtrees if len(t) != 1]
    for pert in (False, True):
        AA = [row[:] for row in A]
        if pert:
            AA[s - 1][s - 2] += mp.mpf(1) / 7
            AA[s - 1][0] -= mp.mpf(1) / 7      # keep c_s (so that c_s = 1 stays exact in the d1 case)
        c = [mp.fsum(r) for r in AA]
        val = {f"c{i}": c[i - 1] for i in range(2, s + 1)}
        val.update({f"a{i}_{j}": AA[i - 1][j - 1] for i in range(3, s + 1) for j in range(2, i)})
        val.update({f"b{i}": b[i - 1] for i in range(1, s + 1)})
        for k, t in enumerate(gtrees):
            val[f"g{k}"] = g[t]
        xs = [val[str(x)] for x in R.gens]
        mx = mp.mpf(0); nz = 0
        for q in eqs:
            v = mp.mpf(0)
            for mon, co in q.terms():
                term = mp.mpf(int(co.numerator)) / int(co.denominator)
                for x, ex in zip(xs, mon):
                    if ex:
                        term *= x ** ex
                v += term
            mx = max(mx, abs(v)); nz += (abs(v) > mp.mpf(10) ** -40)
        print("%-34s (s,p)=(%d,%d) d1=%s lin=%s stab=%s pert=%s: %d unknowns, %d equations, max |eq| = %s, #|eq|>1e-40: %d (beta LS residual %s)"
              % (fname, s, p, d1, cat, stab, pert, len(names), len(eqs), mp.nstr(mx, 3), nz, mp.nstr(worst, 3)), flush=True)


run("s6_p6_eff_p6test_3.txt", 6, 6, False, False)     # non-D(1) (6, 6)
run("s6_p6_eff_p6test_1.txt", 6, 6, True, False)      # D(1) (6, 6)
run("s6_p6_eff_p6test_1.txt", 6, 6, False, False)
run("s7_p7_eff_cat_p7s7C_1.txt", 7, 7, True, True)    # linear (7, 7), D(1)
run("s7_p7_eff_cat_p7s7C_1.txt", 7, 7, False, True)
run("s8_p7_eff_p7s8A_1.txt", 8, 7, True, False)       # (7, 8), D(1)
run("s8_p7_eff_p7s8A_1.txt", 8, 7, False, False)
run("s9_p8_eff_cat_p8s9D_1.txt", 9, 8, True, True)    # linear (8, 9), D(1)
