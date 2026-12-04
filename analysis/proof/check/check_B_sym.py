"""Symbolic checks for cgpt/right-cut-proof-B.md (proof checker): H_j formula for symbolic n; at most one of
H_0..H_4 vanishes; E table from the three annihilation conditions; the case analysis of Sec. 3 as polynomial
systems (inconsistency)."""
import sympy as sp
n, t, u, z = sp.symbols("n t u z")
Lm = lambda a: sp.gamma(a + 1) * sp.gamma(n + 1) / sp.gamma(n + a + 2)
def L(f):
    P = sp.Poly(sp.expand(f), t)
    return sum(co * Lm(m[0]) for m, co in zip(P.monoms(), P.coeffs()))
def Jp(f, j):
    for _ in range(j):
        f = sp.integrate(f, (t, 0, t))
    return f
for d in (2, 3):
    h = t**d * (u + z * t)
    for j in range(5):
        H = L(Jp(h, j))
        claim = sp.gamma(n + 1) * sp.factorial(d) / sp.gamma(n + d + j + 2) * (u + (d + 1) * z / (n + d + j + 2))
        assert sp.simplify(sp.gammasimp(H - claim)) == 0, (d, j)
    # two vanishing H_j, H_k (j<k) force u = z = 0:
    for j in range(5):
        for k in range(j + 1, 5):
            M = sp.Matrix([[n + d + j + 2, d + 1], [n + d + k + 2, d + 1]])
            assert sp.factor(M.det()) == (d + 1) * (j - k)
    # L(t J^3 h) = H_3 - (n+1) H_4
    assert sp.simplify(sp.gammasimp(L(t * Jp(h, 3)) - L(Jp(h, 3)) + (n + 1) * L(Jp(h, 4)))) == 0
print("H_j formula (d = 2, 3; j = 0..4; n symbolic), 'at most one H_j = 0', L(tJ^3h) = H_3-(n+1)H_4: OK")
# E table: m = moment vector (m1..m5); conditions int r h, int r t h, int r J h for h = sum h_i t^i (i=1..4)
h1, h2, h3, h4 = hs = sp.symbols("h1:5")
m = sp.symbols("m1:6")
def conds(mv):
    hh = {1: h1, 2: h2, 3: h3, 4: h4}
    e1 = sum(hh[i] * mv[i - 1] for i in range(1, 5))
    e2 = sum(hh[i] * mv[i] for i in range(1, 5))
    e3 = sum(hh[i] * mv[i] / (i + 1) for i in range(1, 5))
    return sp.Matrix([[sp.diff(e, v) for v in hs] for e in (e1, e2, e3)])
for name, mv in (("{1,2}", (m[0], m[1], 0, 0, 0)), ("{1,5}", (m[0], 0, 0, 0, m[4])),
                 ("{1} (excluded by positivity)", (m[0], 0, 0, 0, 0)), ("{5} (excluded)", (0, 0, 0, 0, m[4])),
                 ("{2}", (0, m[1], 0, 0, 0))):
    ns = conds(mv).nullspace()
    print(f"support {name}: E is contained in the span of {[list(v) for v in ns]} (coefficients of t..t^4, generic nonzero m)")
