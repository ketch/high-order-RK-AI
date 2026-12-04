"""Constructor (2026-12-04): the lob19 construction system (fullsys.py) as polynomials with rational coefficients.

The Lobatto field K = Q(s, t) enters through two variables s, t with 33 s^4 - 30 s^2 + 5 = 0, 11 (s^2 + t^2) = 10
(s = 0.8302.., t = 0.4688..; nodes on [0,1]: (1-s)/2, (1-t)/2, 1/2, (1+t)/2, (1+s)/2).  Weights: w(x) = 1/(42 P6(x)^2),
reduced modulo 33 x^4 - 30 x^2 + 5 to a polynomial in x (x = s or t); w(0) = 1/(42 P6(0)^2), w(+-1) = 1/42.
Opening: c2, c3 (c4 = 3/2 c3), c5, c7 and rows 2..5 are fixed by the parameters; c6, c8, a65, a87 and the other
entries of rows 6..8 are unknowns (stage-order equations).  Interior unknowns as in fullsys.py; v (3), u7, u8 are
auxiliary unknowns with their defining equations.  Fixed: c2 c3 c5 c7 b12 b14 and one extra quantity (FIX).
Notation as in linsys.py / fullsys.py.
"""
import sympy as sp

S = 19
CL = [(11, 12), (13, 14), (8, 15), (9, 16), (10, 17)]
s, t = sp.symbols("s t")
MINP = 33 * s**4 - 30 * s**2 + 5


def legendre6(x):
    return (231 * x**6 - 315 * x**4 + 105 * x**2 - 5) / 16


def inv_mod(expr, x):
    """inverse of a polynomial in x modulo 33 x^4 - 30 x^2 + 5 (as a polynomial in x)."""
    m = sp.Poly(33 * x**4 - 30 * x**2 + 5, x)
    p = sp.Poly(sp.expand(expr), x).rem(m)
    inv = sp.invert(p.as_expr(), m.as_expr(), x)
    return sp.expand(inv)


def red(expr):
    """reduce a polynomial in s, t: t^2 -> 10/11 - s^2, then s^4 via MINP."""
    e = sp.expand(expr)
    p = sp.Poly(e, t)
    out = 0
    for (k,), cf in p.terms():
        q, r = divmod(k, 2)
        out += cf * (sp.Rational(10, 11) - s**2) ** q * t**r
    e = sp.expand(out)
    p = sp.Poly(e, s)
    return sp.expand(p.rem(sp.Poly(MINP, s)).as_expr()) if p.degree() >= 4 else e


def nodes_weights():
    th = [sp.Integer(0), (1 - s) / 2, (1 - t) / 2, sp.Rational(1, 2), (1 + t) / 2, (1 + s) / 2, sp.Integer(1)]
    ws = inv_mod(42 * legendre6(s)**2, s)
    wt = inv_mod(42 * legendre6(t)**2, t)
    w0 = sp.Rational(1, 42) / legendre6(sp.Integer(0))**2
    w = [sp.Rational(1, 42), ws, wt, w0, wt, ws, sp.Rational(1, 42)]
    return th, w


class Poly:
    def __init__(self, fixed, fix_extra, saturate=(), subs=None, drop=()):
        """fixed: dict with rationals for c2 c3 c5 c7 b12 b14; fix_extra: (varname, rational) or None."""
        self.fixed = fixed
        self.fix_extra = fix_extra
        th, w = nodes_weights()
        self.th, self.w = th, w
        lab = {8: 3, 9: 4, 10: 5, 11: 1, 12: 1, 13: 2, 14: 2, 15: 3, 16: 4, 17: 5, 18: 6}
        F = fixed
        c2, c3, c5, c7 = F["c2"], F["c3"], F["c5"], F["c7"]
        c4 = sp.Rational(3, 2) * c3
        c6, c8, a65, a87 = sp.symbols("c6 c8 a65 a87")
        self.c = c = [sp.Integer(0), c2, c3, c4, c5, c6, c7, c8] + [th[lab[i]] for i in range(8, 19)]
        A = [[sp.Integer(0)] * S for _ in range(S)]
        A[1][0] = c2
        A[2][1] = c3**2 / (2 * c2); A[2][0] = c3 - A[2][1]
        A[3][2] = c4**2 / (2 * c3); A[3][0] = c4 - A[3][2]
        x = sp.Matrix([[c3, c4], [c3**2, c4**2]]).LUsolve(sp.Matrix([c5**2 / 2, c5**3 / 3]))
        A[4][2], A[4][3] = x; A[4][0] = c5 - x[0] - x[1]
        self.vars = []
        self.eqs = []

        def V(name):
            v = sp.Symbol(name)
            self.vars.append(v)
            return v
        for nm in ("a61", "a63", "a64"):
            pass
        A[5][0], A[5][2], A[5][3] = V("a61"), V("a63"), V("a64")
        A[5][4] = a65; self.vars += [a65, c6]
        A[6][0], A[6][3], A[6][4], A[6][5] = V("a71"), V("a74"), V("a75"), V("a76")
        A[7][0], A[7][3], A[7][4], A[7][5] = V("a81"), V("a84"), V("a85"), V("a86")
        A[7][6] = a87; self.vars += [a87, c8]
        orders = {5: 3, 6: 4, 7: 4}
        for i, k_max in orders.items():
            for k in range(1, k_max + 1):
                self.eqs.append((f"open{k}({i+1})", sum(A[i][j] * c[j]**(k - 1) for j in range(i)) - c[i]**k / k))
        q = lambda k, i: sum(A[i][j] * c[j]**(k - 1) for j in range(i)) - c[i]**k / k
        v1, v2, v3 = V("v1"), V("v2"), V("v3")
        X = [q(4, 3), q(4, 4), q(4, 5)]; Y = [A[3][2], A[4][2], A[5][2]]
        self.eqs += [("v1", v1 - (X[1] * Y[2] - X[2] * Y[1])), ("v2", v2 - (X[2] * Y[0] - X[0] * Y[2])),
                     ("v3", v3 - (X[0] * Y[1] - X[1] * Y[0]))]
        vv = [v1, v2, v3]
        u7, u8 = V("u7"), V("u8")
        self.eqs += [("u7", u7 - q(5, 6)), ("u8", u8 - q(5, 7))]
        # interior
        al = {}
        for i in range(8, S):
            A[i][0] = V(f"a{i+1}x1")
            al[i] = V(f"al{i+1}")
            for m, j in enumerate((3, 4, 5)):
                A[i][j] = al[i] * vv[m]
            for j in range(6, i):
                A[i][j] = V(f"a{i+1}x{j+1}")
        x1 = [V(f"xa{m}") for m in range(4)]
        z = [sp.Integer(1)] + [V(f"z{m}") for m in range(1, 5)]
        g, ga1, k1, k2, k3 = V("g"), V("ga1"), V("k1"), V("k2"), V("k3")
        self.vars += [s, t]
        b = [sp.Integer(0)] * S
        b[0] = w[0]; b[11] = F["b12"]; b[12] = w[1] - F["b12"]; b[13] = F["b14"]; b[14] = w[2] - F["b14"]
        b[15], b[16], b[17], b[18] = w[3], w[4], w[5], w[6]
        Dn = lambda n, tt: 1 - tt - (1 - tt**(n + 1)) / (n + 1)
        x1.append(-b[17] * Dn(1, c[17]))
        self.A, self.b, self.al = A, b, al
        E = self.eqs.append
        for i in range(8, S):
            for k in range(1, 6):
                E((f"Q{k}({i+1})", q(k, i)))

        def d(n, j):
            return sum(b[i] * c[i]**n * A[i][j] for i in range(j + 1, S)) - b[j] * (1 - c[j]**(n + 1)) / (n + 1)
        x1t = [sp.Integer(0)] * S
        for (I1, I2), xv in zip(CL, x1):
            x1t[I1] = xv; x1t[I2] = -xv
        # h = D2(c18)/D1(c18): multiply K1 by D1(c18) to stay polynomial
        D1c, D2c = Dn(1, c[17]), Dn(2, c[17])
        for j in range(8, 18):
            E((f"D0({j+1})", d(0, j)))
        for j in range(8, 18):
            E((f"D1({j+1})", d(1, j) - x1t[j]))
        for j in range(8, 18):
            E((f"K1({j+1})", D1c * d(2, j) - (D2c + D1c * g * (c[j] - c[17])) * x1t[j]))
        d1A = [sum(x1t[i] * A[i][j] for i in range(j + 1, S)) for j in range(S)]
        for j in range(8, 18):
            E((f"K2({j+1})", d1A[j] - ga1 * (c[j] - c[17]) * x1t[j]))
        W = [sum(x1t[i] * c[i] * A[i][j] for i in range(j + 1, S)) for j in range(S)]
        for (I1, I2) in CL:
            E((f"Wsum({I1+1})", W[I1] + W[I2]))
        E(("W.z", sum(z[m] * W[I1] for m, (I1, I2) in enumerate(CL))))
        for (I1, I2) in CL:
            E((f"D3sum({I1+1})", d(3, I1) + d(3, I2)))
        E(("x3.z", sum(z[m] * d(3, I1) for m, (I1, I2) in enumerate(CL))))
        for m, (I1, I2) in enumerate(CL):
            E((f"Y6q({I1+1})", q(6, I1) - q(6, I2) - k1 * z[m]))
            E((f"Y6al({I1+1})", al[I1] - al[I2] - k2 * z[m]))
            E((f"Y6u({I1+1})", A[I1][6] * u7 + A[I1][7] * u8 - A[I2][6] * u7 - A[I2][7] * u8 - k3 * z[m]))
        E(("beta4", sum(b[i] * c[i]**4 * al[i] for i in range(8, S))))
        E(("d4.u", d(4, 6) * u7 + d(4, 7) * u8))
        E(("d4.c5", sum(d(4, j) * c[j]**5 for j in range(S))))
        for l in range(3):
            E((f"ZX{l}", sum(z[m] * x1[m] * c[I1]**l for m, (I1, I2) in enumerate(CL))))
        Aq = lambda vec, i: sum(A[i][j] * vec[j] for j in range(i))
        q3v = [q(3, i) if i > 0 else 0 for i in range(8)]
        q4v = [q(4, i) if i > 0 else 0 for i in range(8)]
        Aq3 = [Aq(q3v, i) for i in range(8)]
        AAq3 = [Aq(Aq3, i) for i in range(8)]
        Aq4 = [Aq(q4v, i) for i in range(8)]
        E(("COL1", u7 * Aq4[7] - u8 * Aq4[6]))
        E(("COL2", u7 * AAq3[7] - u8 * AAq3[6]))
        E(("minS", MINP))
        E(("minT", 11 * (s**2 + t**2) - 10))
        for nm in saturate:          # exclude degenerate components: nm != 0
            wv = V(f"sat{nm}")
            E((f"sat({nm})", wv * sp.Symbol(nm) - 1))
        if fix_extra is not None:
            nm, val = fix_extra
            E(("FIX", sp.Symbol(nm) - val))
        if subs:                     # fix some unknowns (e.g. the opening c6, c8, a65, a87) at given values
            sd = {sp.Symbol(k): v for k, v in subs.items()}
            self.eqs = [(n, sp.expand(e.subs(sd))) for n, e in self.eqs]
            self.vars = [v for v in self.vars if v not in sd]
        self.eqs = [(n, e) for n, e in self.eqs if n not in drop]

    def residual(self, values):
        """numerical residuals at a dict {symbol name: mpmath value}."""
        subs = {v: values[str(v)] for v in self.vars}
        return [(n, sp.N(e.subs(subs), 30)) for n, e in self.eqs]

    def msolve_input(self, prime, path):
        names = [str(v) for v in self.vars]
        lines = [",".join(names), str(prime)]
        polys = []
        for n, e in self.eqs:
            ee = sp.expand(e)
            num, den = sp.fraction(sp.together(ee))
            pe = sp.expand(num)
            if pe == 0:
                continue
            txt = str(pe).replace("**", "^").replace(" ", "")
            assert "(" not in txt and ")" not in txt, (n, txt[:200])
            polys.append(txt)
        with open(path, "w") as f:
            f.write("\n".join(lines) + "\n" + ",\n".join(polys) + "\n")
        return len(names), len(polys)
