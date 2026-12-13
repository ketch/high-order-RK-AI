"""Independent evaluation of the ordinary II-beta first-pivot equations and of the reflected trace tau.

Written for check A of ChatGPT's round 7 (order 14, 24 stages, II-beta / II-beta).  It re-implements, from the
definitions, the quantities that round6/iib/lift.py computes modulo a prime:

  * the source rows E (cubic in D), P, Q (scale rows) of lift.evaluate, from the polynomial data of input.py
    (exported to JSON by export_iib.py: E, the cofactors t, s, beta, u of rows 4-6, the moments n_1..n_6);
  * tau = det(b I - x L) with W = <f, D_z f>, W' = Ann_{V_6}(f, u, Jf, Ju), H(g,a) = B(g',a) - g'(0)a'(0)/56,
    T(g,a) = B(t g', a), L = T H^{-1}, S g = t g' - (Lg)' + (Lg)'(0) K' + g, x = tr S, b = tr(L S).

B(p,q) = sum p_i q_j i! j!/(i+j+1)!, J = integration from 0, K = the fixed degree-7 polynomial.
The code works over any field given by a small "field" object: mpmath complex numbers (numerical, high precision)
or integers modulo a prime (for comparison with lift.py / paired.quantities).
"""
import json
from fractions import Fraction
from math import factorial
import sympy as sp

K = [0, 1, -27, 225, -825, 1485, -1287, 429]
a_, b_ = sp.symbols('a b')


class ModP:
    def __init__(self, p):
        self.p = p
    def c(self, q):            # rational constant -> field
        q = Fraction(q)
        return q.numerator * pow(q.denominator, -1, self.p) % self.p
    def size(self, x):
        return 1 if x % self.p else 0
    def inv(self, x):
        if x % self.p == 0:
            raise ZeroDivisionError
        return pow(x, -1, self.p)
    def norm(self, x):
        return x % self.p


class Cplx:
    def __init__(self, mp):
        self.mp = mp
    def c(self, q):
        q = Fraction(q)
        return self.mp.mpf(q.numerator) / q.denominator
    def size(self, x):
        return abs(x)
    def inv(self, x):
        return 1 / x
    def norm(self, x):
        return x


def load_polys(path):
    d = json.load(open(path))
    conv = lambda s: sp.Poly(sp.sympify(s.replace('^', '**'), locals={'a': a_, 'b': b_}), a_, b_)
    return dict(E=[conv(s) for s in d['E']], co=[[conv(s) for s in row] for row in d['co']],
                n=[conv(s) for s in d['n']], opening=conv(d['opening']),
                I=[[Fraction(s) for s in row] for row in d['I']])


class Model:
    def __init__(self, path, F):
        self.F = F
        P = load_polys(path)
        def terms(poly):
            return [(m[0], m[1], F.c(Fraction(int(c.p), int(c.q)))) for m, c in poly.terms()]
        self.E = [terms(v) for v in P['E']]
        self.co = [[terms(v) for v in row] for row in P['co']]
        self.n = [terms(v) for v in P['n']]
        self.opening = terms(P['opening'])
        self.I = [[F.c(v) for v in row] for row in P['I']]
        # own inverse moment matrix for comparison
        M = sp.Matrix([[sp.Rational(factorial(i) * factorial(j), factorial(i + j + 2)) for i in range(1, 7)]
                       for j in range(1, 7)]).inv()
        assert all(Fraction(int(M[i, j].p), int(M[i, j].q)) == P['I'][i][j] for i in range(6) for j in range(6))

    def ev(self, T, k, X):
        s = 0
        for i, j, c in T:
            s = s + c * k**i * X**j
        return s

    def horner(self, A, k, X, D):
        v = self.ev(A[-1], k, X)
        for q in A[-2::-1]:
            v = v * D + self.ev(q, k, X)
        return v

    def state(self, k, X, D, c):
        F = self.F
        t, s, beta, u = (self.horner(A, k, X, D) for A in self.co)
        ui = F.inv(u)
        T, s, beta = t * ui, s * ui, beta * ui
        a = [0] + [self.ev(v, k, X) for v in self.n]
        theta = (2 * (3 * (D + T) - D * s) * a[1] + (beta - 3 * (4 - s)) * a[2]) * F.inv(2 * D * T)
        mom = [a[j] * c**j for j in range(1, 7)]
        f = [0] + [sum(mom[j] * self.I[i][j] for j in range(6)) for i in range(6)]
        z = 1 - c * T
        Pr = sum(f[i] * F.c(Fraction(1, (i + 1) * (i + 2))) for i in range(1, 7)) - theta
        Jf1 = sum(f[i] * F.c(Fraction(1, i + 1)) for i in range(1, 7))
        Qr = D * (c * T * Jf1 + (s - 2) * theta + z * f[1] * F.c(Fraction(1, 56))) - 2 * T * theta \
            - (2 * (s - 3) + beta) * a[1]
        Er = self.horner(self.E, k, X, D)
        return dict(T=T, s=s, beta=beta, u=u, a=a, theta=theta, f=f, z=z, y=1 - c * D, res=[Er, Pr, Qr])

    # ---- the reflected trace, from the definitions ----
    def pair(self, p, q):
        F = self.F
        return sum(v * w * F.c(Fraction(factorial(i) * factorial(j), factorial(i + j + 1)))
                   for i, v in enumerate(p) for j, w in enumerate(q))

    @staticmethod
    def der(p):
        return [i * x for i, x in enumerate(p) if i]

    def J(self, p):
        return [0] + [x * self.F.c(Fraction(1, i + 1)) for i, x in enumerate(p)]

    @staticmethod
    def add(p, q, cq=1):
        n = max(len(p), len(q))
        return [(p[i] if i < len(p) else 0) + cq * (q[i] if i < len(q) else 0) for i in range(n)]

    def Dz(self, f, z):
        tf = [0] + self.der(f)
        return self.add(self.add(tf, self.der(f), -z), [z * f[1] * x for x in self.der(K)])

    def kernel(self, rows):
        """Basis of {g in span(t^1..t^6): row . g = 0}; Gaussian elimination with size-based pivoting."""
        F = self.F
        A = [list(r) for r in rows]
        piv = []
        r = 0
        for j in range(6):
            cand = max(range(r, len(A)), key=lambda l: F.size(A[l][j]), default=None)
            if cand is None or F.size(A[cand][j]) == 0:
                continue
            A[r], A[cand] = A[cand], A[r]
            iv = F.inv(A[r][j])
            A[r] = [x * iv for x in A[r]]
            for l in range(len(A)):
                if l != r:
                    m = A[l][j]
                    A[l] = [x - m * y for x, y in zip(A[l], A[r])]
            piv.append(j)
            r += 1
            if r == len(A):
                break
        assert len(piv) == 4, 'rank'
        free = [j for j in range(6) if j not in piv]
        basis = []
        for j in free:
            g = [0] * 7
            g[j + 1] = 1
            for i, pj in enumerate(piv):
                g[pj + 1] = -A[i][j]
            basis.append(g)
        return basis, free

    def tau(self, f, z, details=False):
        F = self.F
        u = self.Dz(f, z)
        mon = [[0] * j + [1] for j in range(1, 7)]
        rows = [[self.pair(v, m) for m in mon] for v in (f, u, self.J(f), self.J(u))]
        N, free = self.kernel(rows)
        left = [f, u]
        H = [[self.pair(self.der(g), w) - g[1] * w[1] * F.c(Fraction(1, 56)) for w in left] for g in N]
        Tm = [[self.pair([0] + self.der(g), w) for w in left] for g in N]
        det = H[0][0] * H[1][1] - H[0][1] * H[1][0]
        di = F.inv(det)
        Hi = [[H[1][1] * di, -H[0][1] * di], [-H[1][0] * di, H[0][0] * di]]
        L = [[sum(Tm[i][l] * Hi[l][j] for l in range(2)) for j in range(2)] for i in range(2)]
        S = []
        memb = []
        for i, g in enumerate(N):
            Lg = self.add([L[i][0] * x for x in N[0]], [L[i][1] * x for x in N[1]])
            Sg = self.add(self.add([0] + self.der(g), self.der(Lg), -1), [Lg[1] * x for x in self.der(K)])
            Sg = self.add(Sg, g)
            row = [Sg[j + 1] for j in free]
            resid = self.add(Sg, self.add([row[0] * x for x in N[0]], [row[1] * x for x in N[1]]), -1)
            memb.append(max((F.size(F.norm(x)) for x in resid), default=0))
            S.append(row)
        x = S[0][0] + S[1][1]
        LS = [[sum(L[i][l] * S[l][j] for l in range(2)) for j in range(2)] for i in range(2)]
        b = LS[0][0] + LS[1][1]
        tau = (b - x * L[0][0]) * (b - x * L[1][1]) - x * x * L[0][1] * L[1][0]
        if details:
            return tau, dict(detH=det, trS=x, b=b, L=L, membership=memb)
        return tau
