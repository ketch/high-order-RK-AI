"""Independent checks for cgpt/right-cut-proof-A.md (proof checker, 2026-12-04).
(a) Sec. 1: monic orthogonal quadratic for t(1-t)^m dt is (2); roots in ratio 2:1 force m = -1.
(b) Sec. 1/3: the h-forms from the annihilation conditions for each (5,5) moment pattern.
(c) Sec. 2: J[t(t-x)(t-x/2)] = t^2 (t-x)^2 / 4.
(d) Sec. 3: monomials h = t^d are excluded by the tail table, for symbolic n.
(e) Sec. 4 rebuilt independently, for n = 0..4: L_n(f) = int (1-t)^n f (exact), G_j = L_n(J^j g) directly,
    row 1 with an explicit unknown c8 (I_{j+1} = c8 I_j, j = 0,1,2) instead of minors; Groebner bases over Q
    in (c8, y, x) / (y, x)."""
import sys
import sympy as sp
t, x, y, m, c8, n_ = sp.symbols("t x y m c8 n")
J = lambda f: sp.integrate(f, (t, 0, t))
out = []
# (a)
k2 = t**2 - 6 * t / (m + 5) + 6 / ((m + 4) * (m + 5))
Lm = lambda f, mm: sp.simplify(sum(co * sp.factorial(a) * sp.gamma(mm + 1) / sp.gamma(mm + a + 2)
                                   for (a,), co in sp.Poly(sp.expand(f), t).terms()))
orth = [sp.simplify(sp.gammasimp(Lm(t * k2 * t**i, m))) for i in range(2)]
r1, r2 = sp.symbols("r1 r2")
sol = sp.solve([sp.Eq(r1 + r2, 6 / (m + 5)), sp.Eq(r1 * r2, 6 / ((m + 4) * (m + 5))), sp.Eq(r1, 2 * r2)], [r1, r2, m], dict=True)
out.append(f"(a) <t k2, t^i>_(1-t)^m, i=0,1: {orth}; roots in ratio 2:1 solve to m = {[s_[m] for s_ in sol]}")
# (b) h = h1 t + h2 t^2 + h3 t^3 annihilated (h, t h, J h) by moments m1..m4
h1, h2, h3 = sp.symbols("h1:4"); hv = [h1, h2, h3]
def hspace(mv):
    eqs = [sum(hv[i] * mv[i] for i in range(3)), sum(hv[i] * mv[i + 1] for i in range(3)),
           sum(hv[i] * mv[i + 1] / (i + 2) for i in range(3))]
    M = sp.Matrix([[sp.diff(e, v) for v in hv] for e in eqs])
    return [sp.factor(sum(v[i] * t**(i + 1) for i in range(3))) for v in M.nullspace()]
M1, M2, M4 = sp.symbols("M1 M2 M4", nonzero=True)
for name, mv in (("geometric (x,x^2,x^3,x^4)", (x, x**2, x**3, x**4)), ("{4}", (0, 0, 0, M4)), ("{1}", (M1, 0, 0, 0)),
                 ("{1,2}", (M1, M2, 0, 0)), ("{2}", (0, M2, 0, 0)), ("{1,4}", (M1, 0, 0, M4))):
    out.append(f"(b) support {name}: h in span {hspace(mv)}")
# (c)
out.append(f"(c) J[t(t-x)(t-x/2)] - t^2(t-x)^2/4 = {sp.expand(J(t*(t-x)*(t-x/2)) - t**2*(t-x)**2/4)}")
# (d) monomials, symbolic n: G_j = L_n(J^j t^d (t-y)) = d!/(n+d+j+1)! * (-y + (d+1)/(n+d+j+2)) up to n!
for d in (1, 2, 3):
    G = [sp.gammasimp(Lm(J(J(J(t**d * (t - y)))) if j == 3 else (J(J(t**d*(t-y))) if j == 2 else (J(t**d*(t-y)) if j == 1 else t**d*(t-y))), n_)) for j in range(4)]
    zeros = [sp.solve(sp.numer(sp.together(g)), y) for g in G]
    out.append(f"(d) h = t^{d}: G_j = 0 iff y in {zeros} (distinct for j=0..3, so at most one G_j = 0); "
               f"G_3 at y=1: {sp.factor(sp.gammasimp(G[3].subs(y, 1)))}")
print("\n".join(out)); sys.stdout.flush()
# (e)
def run(n):
    L = lambda f: sp.integrate((1 - t)**n * sp.expand(f), (t, 0, 1))
    def Jj(f, j):
        for _ in range(j):
            f = J(f)
        return sp.expand(f)
    a = sp.symbols("a0:4")
    pgen = sum(a[i] * t**i for i in range(4))
    fams = [([x, x**2, x**3, x**4], t * (t - x) * (2 * t - x)), ([0, 0, 0, 1], t * (t - x)), ([1, 0, 0, 0], t**2 * (t - x))]
    res = []
    for mv, h in fams:
        solp = sp.solve([L(pgen * t**(i + 1)) - mv[i] for i in range(4)], a, dict=True)[0]
        p = sp.expand(pgen.subs(solp))
        q, rem = sp.div(p, t - y, t)                    # p = q (t-y) + rem, rem = p(y)
        common = [sp.expand(rem), sp.expand(L(q * Jj(h, 2)))]
        g = sp.expand((t - y) * h)
        G = [sp.expand(L(Jj(g, j))) for j in range(4)]
        I = [sp.expand(L(t**j * g)) for j in range(4)]
        tails = [[I[1] - c8 * I[0], I[2] - c8 * I[1], I[3] - c8 * I[2]], [G[1], G[2]], [G[2], G[3]], [G[3], y - 1]]
        for k, tl in enumerate(tails):
            gens = (c8, y, x) if k == 0 else (y, x)
            B = sp.groebner(common + tl, *gens, domain=sp.QQ, order="grevlex")
            res.append(list(B.exprs) == [1])
    return res
for n in range(0, 5):
    r = run(n)
    print(f"(e) n = {n}: Groebner basis = {{1}} for the 12 systems: {r}"); sys.stdout.flush()
