"""Independent checks of weights55_nu.py (proof checker, 2026-12-04).
(a) the cubic's discriminant has no root nu > -1 (so three distinct point masses for every nu > -1);
(b) the 2x3 submatrices for patterns {3,4} and {2,3} have rank 2 for every nu > -1 (unique q);
(c) all 2x2 minors of M (q in W_1) and all 3x3 minors (q in W_2) are nonzero for nu > -1
    (so any two zero moments force q = 0 in W_1, and any three in W_2);
(d) numerical cross-check at nu = 0, 1, 2.5 by quadrature of the moments."""
import itertools
import sympy as sp
nu, x = sp.symbols("nu x")
mu = lambda a: sp.factorial(a) / sp.prod([nu + i for i in range(1, a + 2)])
def roots_gt_m1(expr):
    num = sp.numer(sp.together(sp.factor(expr)))
    if num.free_symbols == set():
        return []
    return [r for r in sp.Poly(num, nu).real_roots() if r > -1]
cub = (nu+5)*(nu+6)*(nu+7)*x**3 - 12*(nu+5)*(nu+6)*x**2 + 36*(nu+5)*x - 24
disc = sp.factor(sp.discriminant(cub, x))
print("(a) discriminant:", disc, " real roots > -1:", roots_gt_m1(disc))
for deg in (1, 2):
    M = sp.Matrix([[mu(k + i) for i in range(deg + 1)] for k in range(1, 5)])
    bad = []
    for rows in itertools.combinations(range(4), deg + 1):
        d = sp.factor(M.extract(list(rows), list(range(deg + 1))).det())
        if d == 0 or roots_gt_m1(d):
            bad.append(rows)
    print(f"(c) W_{deg}: square minors of M with a zero at some nu > -1:", bad)
    if deg == 2:
        for rows in ([2, 3], [1, 2]):
            S = M.extract(rows, [0, 1, 2])
            mins = [sp.factor(S.extract([0, 1], list(c)).det()) for c in itertools.combinations(range(3), 2)]
            common = set.intersection(*[set(roots_gt_m1(m)) for m in mins])
            print(f"(b) rows {rows}: 2x2 minors {mins}; common zeros nu>-1: {common}")
# (d) numerical check: q from (ii),(iii) and point masses
import mpmath as mp
for nv in (0, 1, 2.5):
    w = lambda t, q: (1 - t)**nv * q(t)
    qs = {"ii": lambda t: t**2 - 10*t/(nv+7) + 20/((nv+6)*(nv+7)),
          "iii": lambda t: t**2 - 8*t/(nv+6) + 12/((nv+5)*(nv+6))}
    for name, q in qs.items():
        print("(d) nu", nv, name, [mp.nstr(mp.quad(lambda t: t**k * w(t, q), [0, 1]), 5) for k in range(1, 5)])
    import numpy as np
    for xr in np.roots([float(cf) for cf in sp.Poly(cub.subs(nu, nv), x).all_coeffs()]):
        Mn = np.array([[float(mu(k + i).subs(nu, nv)) for i in range(3)] for k in range(1, 5)])
        P = np.hstack([Mn, -np.array([[1], [xr], [xr**2], [xr**3]])])
        sv = np.linalg.svd(P, compute_uv=False)
        qv = np.linalg.svd(P)[2][-1]; q = qv[:3] / qv[2]
        mom = [mp.quad(lambda t: t**k * (1 - t)**nv * (q[0] + q[1]*t + q[2]*t**2), [0, 1]) for k in range(1, 5)]
        print("(d) nu", nv, "x =", round(float(np.real(xr)), 6), "smallest sv / largest:", sv[-1] / sv[0],
              "quadrature m_{k+1}/m_k:", [mp.nstr(mom[k+1] / mom[k], 6) for k in range(3)])
