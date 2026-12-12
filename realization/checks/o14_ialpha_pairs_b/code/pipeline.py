# Checker B: from an I-alpha source point (D, T) over a ring R (F_p or F_p[D]/(F)) to the opposite eigenlines and
# the opening tests.  Every division asserts a unit (fail fast).  Polynomials in t: lists of ring elements,
# index = power of t.  B(t^i, t^j) = i! j!/(i+j+1)!.
import json
from fractions import Fraction
from math import factorial
import sympy as sp
from ring import NonUnit

KQ = [0, 1, -27, 225, -825, 1485, -1287, 429]
BQ = lambda i, j: Fraction(factorial(i) * factorial(j), factorial(i + j + 1))
KAPPA = Fraction(1, 56)

class _LazyB(dict):
    def __init__(self, R):
        super().__init__(); self.R = R
    def __missing__(self, key):
        v = self.R.c(BQ(*key)); self[key] = v
        return v

class Ctx:
    def __init__(self, R, relfile="data/relations_B.json", srcfile="data/source_eqs.json"):
        self.R = R
        self.Bt = _LazyB(R)
        self.K = [R.c(a) for a in KQ]
        self.Kp = self.der(self.K)
        self.kappa = R.c(KAPPA)
        M = sp.Matrix(6, 6, lambda j, i: sp.Rational(factorial(i + 1) * factorial(j + 1), factorial(i + j + 4)))
        Mi = M.inv()
        self.Minv = [[R.c(Fraction(int(sp.fraction(Mi[i, j])[0]), int(sp.fraction(Mi[i, j])[1]))) for j in range(6)] for i in range(6)]
        rel = json.load(open(relfile))
        self.REL = {st: [r for r in rel[st] if r["degree"] <= 4] for st in ("Ia", "Ib", "IIa")}
        src = json.load(open(srcfile))
        self.src = src
        Ds, Ts = sp.symbols("D T")
        self.srcfun = {}
        for key in ("s", "beta", "n2", "n1"):
            num, den = sp.fraction(sp.factor(sp.sympify(src[key])))
            self.srcfun[key] = (sp.Poly(num, Ds, Ts).terms(), sp.Poly(den, Ds, Ts).terms())
        self.Pc = src["P"]; self.Qc = src["Q"]

    # --- polynomial helpers
    def z0(self): return self.R.zero
    def add(self, *fs):
        L = max(len(f) for f in fs)
        return [sum((f[i] for f in fs if i < len(f)), self.R.zero) for i in range(L)]
    def scal(self, a, f): return [a * x for x in f]
    def der(self, f): return [f[i] * i for i in range(1, len(f))] or [self.R.zero]
    def mulT(self, f): return [self.R.zero] + list(f)
    def J(self, f): return [self.R.zero] + [f[i] * self.R.c(Fraction(1, i + 1)) for i in range(len(f))]
    def B(self, f, g):
        s = self.R.zero
        for i, a in enumerate(f):
            if isinstance(a, int) and a == 0:
                continue
            for j, b in enumerate(g):
                s = s + (a * b) * self.Bt[(i, j)]
        return s
    def Bmon(self, f, j):  # B(f, t^j)
        s = self.R.zero
        for i, a in enumerate(f):
            s = s + a * self.Bt[(i, j)]
        return s
    def Dop(self, z, f):
        fp = self.der(f)
        return self.add(self.mulT(fp), self.scal(-z, fp), self.scal(z * fp[0], self.Kp))
    def ev(self, terms, D, T):
        s = self.R.zero
        for (a, b), cf in terms:
            s = s + (D ** a) * (T ** b) * int(cf)
        return s
    def iszero_poly(self, f): return all(x.iszero() for x in f)

    # --- source
    def source(self, D, T, cval=None, log=print):
        R = self.R
        info = {}
        for nm, g in (("D", D), ("T", T), ("D-1", D - 1), ("T-1", T - 1), ("D-T", D - T)):
            if not g.isunit():
                raise NonUnit("guard " + nm)
        vals = {}
        for key, (num, den) in self.srcfun.items():
            vals[key] = self.ev(num, D, T) / self.ev(den, D, T)
        s, beta, n2, n1 = vals["s"], vals["beta"], vals["n2"], vals["n1"]
        dpar = n2 * R.c(Fraction(1, 2)) - 1
        assert dpar.isunit(), "d = 0"
        P = [self.ev([((a, b), cf) for a, b, cf in co], D, T) for co in self.Pc]
        Q = [self.ev([((a, b), cf) for a, b, cf in co], D, T) for co in self.Qc]
        info["P_lead_unit"] = P[-1].isunit(); info["P_const_unit"] = P[0].isunit()
        g = poly_gcd_ring(P, Q)
        info["gcd_deg"] = len(g) - 1
        assert len(g) == 2, "gcd(P,Q) not linear: degree %d" % (len(g) - 1)
        c = -g[0] / g[1]
        assert peval(P, c).iszero() and peval(Q, c).iszero()
        assert c.isunit(), "scale c not a unit"
        if cval is not None:
            assert (c - cval).iszero()
        y = 1 - c * D; z = 1 - c * T
        nn = [n1, n2, R.c(6), R.c(12), R.c(20), R.c(30)]
        m = [nn[j] * c ** (j + 1) for j in range(6)]
        f = [R.zero] + [sum((self.Minv[i][j] * m[j] for j in range(6)), R.zero) for i in range(6)]
        for j in range(6):
            assert (self.Bmon(self.J(f), j + 1) - m[j]).iszero()
        v = self.Dop(z, f)
        u = self.add(v, self.scal(s, f))
        E = self.add(self.Dop(y, u), u, self.scal(-beta, f))
        assert self.iszero_poly(E), "source identity fails"
        return dict(c=c, y=y, z=z, s=s, beta=beta, f=f, v=v, u=u, n1=n1, n2=n2, info=info)

    # --- opposite plane: kernel in V_6 of B(f,.), B(tf,.), B(Jf,.), B(v,.)
    def kernel_plane(self, rows_polys):
        R = self.R
        M = [[self.Bmon(a, j) for j in range(1, 7)] for a in rows_polys]
        piv = []
        r = 0
        for col in range(6):
            pr = next((i for i in range(r, len(M)) if M[i][col].isunit()), None)
            if pr is None:
                # require that the column is entirely zero below r, otherwise the pivot structure is not uniform
                assert all(M[i][col].iszero() for i in range(r, len(M))), "non-uniform pivot in column %d" % col
                continue
            M[r], M[pr] = M[pr], M[r]
            iv = M[r][col].inv()
            M[r] = [a * iv for a in M[r]]
            for i in range(len(M)):
                if i != r and not M[i][col].iszero():
                    fct = M[i][col]
                    M[i] = [a - fct * b for a, b in zip(M[i], M[r])]
            piv.append(col); r += 1
        assert r == len(rows_polys), "rank %d < %d" % (r, len(rows_polys))
        free = [cc for cc in range(6) if cc not in piv]
        basis = []
        for fc in free:
            vec = [R.zero] * 6
            vec[fc] = R.one
            for i, cc in enumerate(piv):
                vec[cc] = -M[i][fc]
            basis.append([R.zero] + vec)
        return basis, free

    def operator(self, plane, other):
        """node operator on `plane` (2 polys) from the pairing with the opposite plane `other` (2 polys)
        H_ik = B(g_i', a_k) - kappa g_i'(0) a_k'(0), T0_ik = B(t g_i', a_k), L = T0 H^{-1} (row convention)."""
        H = [[None, None], [None, None]]; T0 = [[None, None], [None, None]]
        for i in range(2):
            gp = self.der(plane[i])
            for k in range(2):
                ap = self.der(other[k])
                H[i][k] = self.B(gp, other[k]) - self.kappa * gp[0] * ap[0]
                T0[i][k] = self.B(self.mulT(gp), other[k])
        detH = H[0][0] * H[1][1] - H[0][1] * H[1][0]
        assert detH.isunit(), "det H not a unit"
        idet = detH.inv()
        Hi = [[H[1][1] * idet, -H[0][1] * idet], [-H[1][0] * idet, H[0][0] * idet]]
        L = mat2(T0, Hi)
        return L

    def S_matrix(self, plane, free, L):
        """S g_i = t g_i' - (L g_i)' + (L g_i)'(0) K' expressed in the plane basis; asserts membership"""
        S = []
        for i in range(2):
            Lg = self.add(self.scal(L[i][0], plane[0]), self.scal(L[i][1], plane[1]))
            Lgp = self.der(Lg)
            Sg = self.add(self.mulT(self.der(plane[i])), self.scal(-1, Lgp), self.scal(Lgp[0], self.Kp))
            Sg = Sg + [self.R.zero] * (8 - len(Sg))
            coords = [Sg[free[0] + 1], Sg[free[1] + 1]]
            rec = self.add(self.scal(coords[0], plane[0]), self.scal(coords[1], plane[1]))
            rec = rec + [self.R.zero] * (8 - len(rec))
            assert all((a - b).iszero() for a, b in zip(Sg, rec)), "S g not in the plane"
            S.append(coords)
        return S

    def moments(self, g):
        return [self.Bmon(self.J(g), j) for j in range(1, 7)]

    def rel_values(self, st, m):  # m = [m1..m6]
        mm = m[1:]
        out = []
        for r in self.REL[st]:
            s = self.R.zero
            for e, a in r["terms"]:
                term = self.R.c(a)
                for j in range(5):
                    if e[j]:
                        term = term * mm[j] ** e[j]
                s = s + term
            out.append(s)
        return out

    def hankel_Ia(self, m):
        e = [m[j - 1] * self.R.c(Fraction(1, j * (j - 1))) for j in range(3, 7)]
        return [e[0] * e[2] - e[1] * e[1], e[0] * e[3] - e[1] * e[2], e[1] * e[3] - e[2] * e[2]]

    def hankel_IIa(self, m):
        w = [m[j - 1] * self.R.c(Fraction(1, j)) for j in range(2, 7)]
        Hm = [[w[0], w[1], w[2]], [w[1], w[2], w[3]], [w[2], w[3], w[4]]]
        return det3(Hm)

    def opening_report(self, m):
        rep = {}
        for st in ("Ia", "Ib", "IIa"):
            vals = self.rel_values(st, m)
            rep[st] = (sum(1 for x in vals if x.isunit()), sum(1 for x in vals if x.iszero()), len(vals))
        rep["Ia_hankel"] = [x.rep() for x in self.hankel_Ia(m)]
        rep["IIa_hankel"] = self.hankel_IIa(m).rep()
        return rep

    def full(self, D, T, log=print, cval=None):
        R = self.R
        src = self.source(D, T, cval=cval)
        f, v, u, z = src["f"], src["v"], src["u"], src["z"]
        rows = [f, self.mulT(f), self.J(f), v]
        plane, free = self.kernel_plane(rows)
        for a in rows + [u]:
            for g in plane:
                assert self.B(a, g).iszero()
        L = self.operator(plane, [f, u])
        S = self.S_matrix(plane, free, L)
        Tp = [[S[0][0] + 1, S[0][1]], [S[1][0], S[1][1] + 1]]
        tr = Tp[0][0] + Tp[1][1]
        LT = mat2(L, Tp)
        b = LT[0][0] + LT[1][1]
        M = [[b - tr * L[0][0], -tr * L[0][1]], [-tr * L[1][0], b - tr * L[1][1]]]
        tau = M[0][0] * M[1][1] - M[0][1] * M[1][0]
        res = dict(src=src, plane=plane, L=L, t=tr, b=b, tau=tau)
        if not tau.iszero():
            res["tau_zero"] = False
            return res
        res["tau_zero"] = True
        assert tr.isunit(), "trace t not a unit"
        w = b / tr
        trL = L[0][0] + L[1][1]
        Y = trL - w
        assert (w - Y).isunit(), "eigenvalues not distinct"
        detL = L[0][0] * L[1][1] - L[0][1] * L[1][0]
        assert (w * Y - detL).iszero(), "w, Y are not the eigenvalues of L"
        res["w"], res["Y"] = w, Y
        eig = {}
        for name, lam in (("w", w), ("Y", Y)):
            cands = [(L[1][0], lam - L[0][0]), (lam - L[1][1], L[0][1])]
            g = None
            for r in cands:
                gg = self.add(self.scal(r[0], plane[0]), self.scal(r[1], plane[1]))
                if gg[1].isunit():
                    g = self.scal(gg[1].inv(), gg)
                    rr = r
                    break
            assert g is not None, "no eigenvector with unit t-coefficient for " + name
            # r L = lam r
            assert (rr[0] * L[0][0] + rr[1] * L[1][0] - lam * rr[0]).iszero()
            assert (rr[0] * L[0][1] + rr[1] * L[1][1] - lam * rr[1]).iszero()
            # D_lam g in plane (eigenline of node lam)
            eig[name] = (lam, g)
        out = {}
        for name, other in (("w", "Y"), ("Y", "w")):
            lam, g = eig[name]           # simple node of the opposite end
            mu, h = eig[other]           # double node and its eigenline
            # opposite scalar identity at the double eigenline: (D_mu + 1) h must lie on the line of g
            Dh = self.add(self.Dop(mu, h), h)
            Dh = Dh + [R.zero] * (8 - len(Dh))
            ratio = Dh[1] * g[1].inv()
            scalar_ok = all((Dh[i] - ratio * (g[i] if i < len(g) else R.zero)).iszero() for i in range(8))
            # local form: D_lam g + s' g on the double eigenline, 12 joint moments with the source plane
            Dg = self.Dop(lam, g)
            # s' from the t-coefficient: (Dg + s' g) proportional to h, h_1 = 1
            # solve via two coefficients: Dg + s' g = k h  -> coefficients t^1, t^2
            a1, a2 = Dg[1], Dg[2]; g1, g2 = g[1], g[2]; h1, h2 = h[1], h[2]
            det = g1 * h2 - g2 * h1
            sp_ = None
            if det.isunit():
                sp_ = (a2 * h1 - a1 * h2) / det  # from a + s' g = k h
                vv = self.add(Dg, self.scal(sp_, g))
                kk = vv[1] / h1
                local_ok = all((vv[i] - kk * (h[i] if i < len(h) else R.zero)).iszero() for i in range(len(vv)))
            else:
                local_ok = None
            jm = []
            for a in (f, u):
                for d_ in (g, h):
                    jm += [self.B(a, d_), self.B(self.mulT(a), d_), self.B(self.J(a), d_)]
            joint_ok = all(x.iszero() for x in jm)
            m = self.moments(g)
            out[name] = dict(lam=lam, scalar_ok=scalar_ok, local_ok=local_ok, joint_ok=joint_ok,
                             opening=self.opening_report(m), m=m, g=g)
        res["assign"] = out
        # self-control: the source functional B(Jf, .)
        res["self"] = self.opening_report(self.moments(f))
        return res

def mat2(A, B):
    return [[A[i][0] * B[0][k] + A[i][1] * B[1][k] for k in range(2)] for i in range(2)]

def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))

def peval(P, x):
    acc = P[-1]
    for a in reversed(P[:-1]):
        acc = acc * x + a
    return acc

def ptrim(P):
    while P and P[-1].iszero():
        P = P[:-1]
    return P

def poly_gcd_ring(P, Q):
    """Euclid over the ring; every leading coefficient must be a unit or zero (fail fast otherwise)."""
    a, b = ptrim(list(P)), ptrim(list(Q))
    if len(a) < len(b):
        a, b = b, a
    while b:
        lb = b[-1]
        if not lb.isunit():
            raise NonUnit("non-unit leading coefficient in Euclid")
        ib = lb.inv()
        a = list(a)
        while len(a) >= len(b):
            q = a[-1] * ib
            sh = len(a) - len(b)
            for i in range(len(b)):
                a[sh + i] = a[sh + i] - q * b[i]
            a = a[:-1]
            # leading coefficients that vanish only in some components make the remainder degree non-uniform
            while a and a[-1].iszero():
                a = a[:-1]
            if a and not a[-1].isunit() and len(a) >= len(b):
                raise NonUnit("non-unit leading coefficient during division")
        a, b = b, ptrim(a)
        if b and not b[-1].isunit():
            raise NonUnit("non-unit leading coefficient of remainder")
    return a
