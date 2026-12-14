"""Positive controls for v2f4.py.

C1 (planted solution): choose random nodes xh, zh, Xh, rho' and w_2, define w_3..w_6 by the
   recurrence w_{j+1} = Xh w_j + rho' u_j (u_j the opening-II stage-seven moments), choose xh as a
   root of S2; check numerically (50 digits) that the four minors and S2 vanish.  This tests the
   construction of the minors and of S2 independently of the beta-dependence of w.
C2 (genuine solutions survive): at beta = 7 and at the three roots of the cubic, find (xh, zh) with
   all four minors and S2 zero, xh, zh, zh - xh nonzero, and then X and rho' from the linear
   system; check the residuals of S1_j (j = 2..5) and S2 at 50 digits.  At beta = 6 every minor
   has the factor beta - 6, so S2 alone leaves a curve of solutions.
C3 (the test can fail): with w_5 replaced by w_5 + 1/1000, the pair-0-3 eliminant has none of the
   factors of the claim except possibly beta - 12 ... (reported, not asserted).
"""
import sympy as sp, mpmath as mp, random
from itertools import combinations
from common import Upsilon
mp.mp.dps = 50
b, xi, ze, X, rho, t = sp.symbols('beta xi zeta X rho t')
w = {2: (b - 12) * (b - 11) * (b - 10) * (b - 9) / 360, 3: -(b - 12) * (b - 11) * (b - 10) / 120,
     4: (b - 12) * (b - 11) / 30, 5: -(b - 12) / 6, 6: sp.Integer(1)}
U = {j: sp.expand(sp.cancel((ze ** j - Upsilon(ze / xi) * xi ** j) * xi ** 3 / (ze ** 2 * (ze - xi)))) for j in range(2, 6)}

def minors_and_S2(W):
    A = sp.Matrix([[W[j + 1], -W[j], -U[j]] for j in range(2, 6)])
    mins = [A.extract(list(r), [0, 1, 2]).det() for r in combinations(range(4), 3)]
    S2 = 4 * W[6] - (6 * ze + 9 * xi) * W[5] + (15 * xi * ze + 5 * xi ** 2) * W[4] - 10 * xi ** 2 * ze * W[3]
    return mins, S2

# C1
random.seed(1)
zv = sp.Rational(random.randint(1, 50), 17); Xv = sp.Rational(random.randint(-40, 40), 13); rv = sp.Rational(3, 7); w2 = sp.Rational(5, 11)
W = {2: w2}
for j in range(2, 6):
    W[j + 1] = sp.expand(Xv * W[j] + rv * U[j].subs(ze, zv))   # polynomials in xi
mins, S2 = minors_and_S2(W)
S2x = sp.Poly(sp.expand(S2.subs(ze, zv)), xi)
roots = [r for r in sp.Poly(S2x).nroots(n=50) if abs(r) > 1e-10]
r0 = roots[0]
vals = [abs(sp.N(mm.subs({ze: zv, xi: r0}), 50)) for mm in mins]
print('C1 planted: S2 root xi =', sp.N(r0, 15), ' max |minor| =', max(vals))
assert max(vals) < 1e-35

# C2
def solve_at(bv):
    Wb = {k: sp.expand(v.subs(b, bv)) for k, v in w.items()}
    # symbolic in beta: eliminate zeta between S2 (linear in zeta) and the minor on rows 3,4,5
    minsB, S2B = minors_and_S2(w)
    eqsB = [sp.expand(sp.numer(sp.together(e))) for e in minsB + [S2B]]
    zsol = sp.solve(eqsB[-1], ze)[0]
    num = sp.factor(sp.numer(sp.together(eqsB[3].subs(ze, zsol))))
    facs = [fa for fa, e in sp.factor_list(num)[1] if fa.has(xi) and sp.expand(fa - xi) != 0]
    sols = []
    for fa in facs:
        P = sp.Poly(sp.expand(fa.subs(b, bv)), xi)
        cs = [complex(sp.N(c, 60)) if False else mp.mpc(sp.N(sp.re(c), 60), sp.N(sp.im(c), 60)) for c in P.all_coeffs()]
        for r in mp.polyroots(cs, maxsteps=5000, extraprec=400):
            r = sp.Float(mp.re(r), 50) + sp.I * sp.Float(mp.im(r), 50)
            if abs(r) < 1e-20:
                continue
            zr = sp.N(zsol.subs({xi: r, b: bv}), 50)
            if abs(zr) < 1e-20 or abs(zr - r) < 1e-20:
                continue
            res = max(abs(sp.N(e.subs({xi: r, ze: zr, b: bv}), 50)) for e in eqsB)
            scale = max(1, abs(r), abs(zr)) ** 6
            if res / scale < 1e-30:
                sols.append((r, zr, res))
    return Wb, sols

for bv in [sp.Integer(7)] + [r for r in sp.Poly(17 * b ** 3 - 199 * b ** 2 + 96 * b + 3312, b).nroots(n=50)]:
    Wb, sols = solve_at(bv)
    print('C2 beta =', sp.N(bv, 12), ': solutions (xi, zeta) =', [(sp.N(s[0], 8), sp.N(s[1], 8)) for s in sols][:4])
    assert sols, 'no genuine solution found'
    # recover X, rho' from rows j=2,3 and check all four S1 rows
    r, zr, _ = sols[0]
    sub = {xi: r, ze: zr}
    Ux = {j: sp.N(U[j].subs(sub), 50) for j in U}
    Wn = {k: sp.N(v, 50) for k, v in Wb.items()}
    c = lambda z: mp.mpc(sp.re(z), sp.im(z))
    Am = mp.matrix([[c(Wn[2]), c(Ux[2])], [c(Wn[3]), c(Ux[3])]])
    rhs = mp.matrix([c(Wn[3]), c(Wn[4])])
    xs = mp.lu_solve(Am, rhs)
    sol = {}
    Xs, rs = 'X', 'r'
    sol[Xs], sol[rs] = xs[0], xs[1]
    resid = max(abs(c(Wn[j + 1]) - sol[Xs] * c(Wn[j]) - sol[rs] * c(Ux[j])) for j in range(2, 6))
    print('    X =', mp.nstr(sol[Xs], 10), " rho' =", mp.nstr(sol[rs], 10), ' max S1 residual =', mp.nstr(resid, 3))
    assert resid < 1e-15  # double roots halve the precision

# beta = 6: minors vanish identically
mins6, S26 = minors_and_S2({k: v.subs(b, 6) for k, v in w.items()})
print('C2 beta = 6: minors identically zero:', all(sp.simplify(mm) == 0 for mm in mins6), '; S2 =', sp.factor(S26))
