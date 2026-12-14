"""Step 4 (numerical cross-check, [N]). Follow X numerically away from each counted point and fit the order of Q_L.

For lambda_0 = lambda* + eps (eps = 10^-3 ... 10^-7), solve the eight equations by Newton's method in mpmath
(120 digits) in the affine chart of the point, starting at the point itself (cubic points) or at a small
displacement off the section (t^5 point), and print log|Q_L| / log eps.  Uses only core.py's equation builder and
Q_L, not the series code of s2/s4.
"""
import sys
import mpmath as mp
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import core

mp.mp.dps = 120


class R:
    """thin wrapper so that core's Fraction coefficients multiply mpf values"""


def tompf(x):
    if isinstance(x, Fr):
        return mp.mpf(x.numerator) / x.denominator
    return x


def forms(lam, f, g):
    # core works with any ring supporting + and * with Fractions; mpf * Fraction is not supported, so convert
    # by evaluating the bilinear tensor numerically.
    return [e for e in core.eight_forms(lam, f, g, mp.mpf(0))]


# monkeypatch core.pair to convert Fraction weights to mpf
from math import factorial
def pair_mp(p, q, zero):
    s = zero
    for i, a in p.items():
        for j, b in q.items():
            s = s + tompf(a) * tompf(b) * (mp.mpf(factorial(i) * factorial(j)) / factorial(i + j + 1))
    return s


core.pair = pair_mp
_orig_Jint = core.Jint
core.Jint = lambda p: {e + 1: tompf(v) / (e + 1) for e, v in p.items()}


def QL(lam, f, g):
    """Q_L written out again in mpf arithmetic (no Fraction*mpf products)."""
    S = core.SL(lam, g, mp.mpf(0))
    beta = list(f)
    m = [S[i + 2] / ((i + 2) * (i + 3)) for i in range(5)]
    b = -sum(beta[i] * m[i + 1] for i in range(4))
    d = -beta[4] * sum(beta[i] * m[i + 2] for i in range(3)) - beta[3] * b
    b4 = beta[4]
    M = mp.matrix([[m[0], m[1], m[2], b4 * m[3]], [m[1], m[2], m[3], b4 * m[4]], [m[2], m[3], m[4], b],
                   [b4 * m[3], b4 * m[4], b, d]])
    return mp.det(M)


def newton(lam, fixed_f, fixed_g, z0, fi, gi, iters=200):
    """unknowns: f[i] for i in fi, g[j] for j in gi; other entries fixed."""
    z = [mp.mpf(x) for x in z0]

    def assemble(z):
        f = list(fixed_f)
        g = list(fixed_g)
        for c, i in enumerate(fi):
            f[i] = z[c]
        for c, j in enumerate(gi):
            g[j] = z[len(fi) + c]
        return f, g

    for it in range(iters):
        f, g = assemble(z)
        E = forms(lam, f, g)
        # Jacobian by bilinearity
        Jm = mp.matrix(8, 8)
        for c, i in enumerate(fi):
            e = [mp.mpf(0)] * 5
            e[i] = mp.mpf(1)
            col = forms(lam, e, g)
            for k in range(8):
                Jm[k, c] = col[k]
        for c, j in enumerate(gi):
            e = [mp.mpf(0)] * 5
            e[j] = mp.mpf(1)
            col = forms(lam, f, e)
            for k in range(8):
                Jm[k, len(fi) + c] = col[k]
        try:
            dz = mp.lu_solve(Jm, mp.matrix([-x for x in E]))
        except ZeroDivisionError:
            dz = mp.qr_solve(Jm, mp.matrix([-x for x in E]))[0]
        z = [z[c] + dz[c] for c in range(8)]
        if mp.norm(dz) < mp.mpf(10) ** (-100):
            break
    f, g = assemble(z)
    res = max(abs(x) for x in forms(lam, f, g))
    return f, g, res, it


def main():
    out = []
    # cubic points: lambda* = 1/2 and the four real roots of theta_4
    th = [66, -132, 84, -18, 1]
    roots = sorted(mp.polyroots(th, maxsteps=200, extraprec=200), key=lambda r: mp.re(r))
    out.append(f"roots of theta_4: {[mp.nstr(r, 20) for r in roots]}")
    nodes = [mp.mpf(1) / 2] + [mp.re(r) for r in roots]
    for lst in nodes:
        fstar = [mp.mpf(1), -5 / lst, 5 / lst ** 2, mp.mpf(0), mp.mpf(0)]
        # g*: kernel of the 8x5 system (numerical, via SVD-free least squares on 4 rows + g1 = 1)
        M = mp.matrix(8, 5)
        for j in range(5):
            e = [mp.mpf(0)] * 5
            e[j] = mp.mpf(1)
            col = forms(lst, fstar, e)
            for k in range(8):
                M[k, j] = col[k]
        A = mp.matrix(8, 4)
        bvec = mp.matrix(8, 1)
        for k in range(8):
            for j in range(4):
                A[k, j] = M[k, j + 1]
            bvec[k] = -M[k, 0]
        sol = mp.lu_solve(A.T * A, A.T * bvec)
        gstar = [mp.mpf(1)] + [sol[j] for j in range(4)]
        out.append(f"node {mp.nstr(lst, 15)}: residual of g* = {mp.nstr(mp.norm(M * mp.matrix(gstar)), 5)}")
        prevq = None
        for k in range(3, 8):
            eps = mp.mpf(10) ** (-k)
            f, g, res, it = newton(lst + eps, fstar, gstar, fstar[1:] + gstar[1:], [1, 2, 3, 4], [1, 2, 3, 4])
            q = QL(lst + eps, f, g)
            out.append(f"   eps=1e-{k}: Newton residual {mp.nstr(res, 3)} ({it} it), f5 = {mp.nstr(f[4], 6)}, "
                       f"|Q_L| = {mp.nstr(abs(q), 6)}, local slope = "
                       f"{'' if prevq is None else mp.nstr(mp.log(abs(q) / abs(prevq)) / mp.log(mp.mpf(10) ** -1), 8)}")
            prevq = q
    # t^5 point: chart f5 = 1, g1 = 1. Fix s = f_4 (nonzero, so the section f = t^5 is excluded) and solve the
    # eight equations for (lambda_0, f_1, f_2, f_3, g_2..g_5); start at the section point with lambda_0 = 1/2.
    gsec = [mp.mpf(1), mp.mpf(-22), mp.mpf(132), mp.mpf(-286), mp.mpf(1001) / 5]
    out.append("t^5 point at lambda_0 = 1/2: X followed with s = f_4 fixed, unknowns (lambda_0, f_1, f_2, f_3, g_2..g_5)")
    prev = None
    for k in range(2, 8):
        sv = mp.mpf(10) ** (-k)
        # start: lambda_0 = 1/2 + s, f_1, f_2, f_3 = s^4, s^3, s^2, g at the section (the exact point lambda_0 = 1/2,
        # f_1 = f_2 = f_3 = 0 has a singular Jacobian); no information from the series code is used
        z = [mp.mpf(1) / 2 + sv, sv ** 4, sv ** 3, sv ** 2] + gsec[1:]
        for it in range(200):
            lam = z[0]
            f = [z[1], z[2], z[3], sv, mp.mpf(1)]
            g = [mp.mpf(1)] + z[4:]
            E = forms(lam, f, g)
            Jm = mp.matrix(8, 8)
            dl = [a - b for a, b in zip(forms(mp.mpf(1), f, g), forms(mp.mpf(0), f, g))]
            for kk in range(8):
                Jm[kk, 0] = dl[kk]
            for c, i in enumerate([0, 1, 2]):
                e = [mp.mpf(0)] * 5
                e[i] = mp.mpf(1)
                col = forms(lam, e, g)
                for kk in range(8):
                    Jm[kk, 1 + c] = col[kk]
            for c, j in enumerate([1, 2, 3, 4]):
                e = [mp.mpf(0)] * 5
                e[j] = mp.mpf(1)
                col = forms(lam, f, e)
                for kk in range(8):
                    Jm[kk, 4 + c] = col[kk]
            dz = mp.lu_solve(Jm, mp.matrix([-x for x in E]))
            z = [z[c] + dz[c] for c in range(8)]
            if mp.norm(dz) < mp.mpf(10) ** (-100):
                break
        lam = z[0]
        f = [z[1], z[2], z[3], sv, mp.mpf(1)]
        g = [mp.mpf(1)] + z[4:]
        res = max(abs(x) for x in forms(lam, f, g))
        q = QL(lam, f, g)
        slope = "" if prev is None else mp.nstr(mp.log(abs(q) / abs(prev)) / mp.log(mp.mpf(10) ** (-1)), 8)
        prev = q
        out.append(f"   s=1e-{k}: residual {mp.nstr(res, 3)} ({it} it), (lambda_0-1/2)/s = {mp.nstr((lam - mp.mpf(1)/2) / sv, 12)}, "
                   f"f_1/s^4 = {mp.nstr(f[0] / sv ** 4, 8)}, |Q_L| = {mp.nstr(abs(q), 8)}, local slope = {slope}")
    print("\n".join(out))


if __name__ == "__main__":
    main()
