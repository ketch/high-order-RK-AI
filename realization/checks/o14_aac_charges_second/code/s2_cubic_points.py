"""Step 2. The points of Z with the cubic dependent left shape, over lambda_0 = 1/2 and over the roots of theta_4.

Exact arithmetic in Q and in Q(alpha) = Q[x]/(theta_4) (theta_4 irreducible over Q, checked in s1). Working over
the field Q(alpha) treats the four conjugate roots at once: the eight equations and Q_L have rational coefficients,
so a Galois conjugation maps the computation at one root to the computation at another.

For each node lambda*:
  * the kernel of the 8x5 system in g at f = f* (cubic shape) and its dimension;
  * the Jacobian of the eight equations with respect to 8 affine coordinates (f_1 = 1 and one g coordinate fixed);
    if it is invertible, the point is a smooth point of Z with lambda_0 - lambda* as local parameter, so exactly one
    place of the normalization lies over it and it is unramified over the lambda_0-line;
  * the unique power-series branch (f(tau), g(tau)), lambda_0 = lambda* + tau, verified to satisfy all eight
    equations to the working precision;
  * the order in tau of Q_L, of Q_R, of f_5, f_1 f_5 g_1 g_5 and of the coupling pair(Jf, g) on that branch.
"""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import core
from core import NF, PS, iszero
import linalg

N = int(sys.argv[1]) if len(sys.argv) > 1 else 8


def unit(j, zero, one):
    v = [zero] * 5
    v[j] = one
    return v


def analyse(K, label):
    zero, one = K(0), K(1)
    lam = K.gen()
    out = [f"=== node {label} (field degree {K.d}) ==="]
    fstar = [one, zero - 5 / lam, 5 / (lam * lam), zero, zero]
    # 8x5 matrix in g
    cols = [core.eight_forms(lam, fstar, unit(j, zero, one), zero) for j in range(5)]
    M = [[cols[j][k] for j in range(5)] for k in range(8)]
    rk = linalg.rank(M)
    ker = linalg.nullspace(M, zero, one)
    out.append(f"rank of the 8x5 system in g at f*: {rk}; kernel dimension {len(ker)}")
    assert rk == 4 and len(ker) == 1
    g = ker[0]
    jn = next(j for j in range(5) if not iszero(g[j]))
    g = [x / g[jn] for x in g]
    out.append(f"f* = {fstar}")
    out.append(f"g* (normalized g_{jn + 1} = 1) = {g}")
    out.append(f"nonzero coefficients of g*: {[j + 1 for j in range(5) if not iszero(g[j])]}; "
               f"f*_4 = f*_5 = 0: {iszero(fstar[3]) and iszero(fstar[4])}")
    E0 = core.eight_forms(lam, fstar, g, zero)
    out.append(f"eight forms at the point all zero: {all(iszero(e) for e in E0)}")
    out.append(f"coupling pair(Jf*, g*) = {core.coupling(fstar, g, zero)}")
    out.append(f"Q_L at the point = {core.QL(lam, fstar, g, zero, one)}; Q_R = {core.QR(lam, fstar, g, zero, one)}")

    # unknowns: f_2..f_5 (f_1 = 1) and g_j, j != jn
    fidx = [1, 2, 3, 4]
    gidx = [j for j in range(5) if j != jn]
    Jcols = []
    for i in fidx:
        Jcols.append(core.eight_forms(lam, unit(i, zero, one), g, zero))
    for j in gidx:
        Jcols.append(core.eight_forms(lam, fstar, unit(j, zero, one), zero))
    # derivative in lambda: forms are affine in lambda; d/dlam of (t-lam)p is -p
    Jmat = [[Jcols[c][k] for c in range(8)] for k in range(8)]
    rJ = linalg.rank(Jmat)
    out.append(f"rank of the 8x8 Jacobian in (f_2..f_5, g_j (j != {jn + 1})): {rJ}")
    assert rJ == 8

    # power series branch lambda = lam + tau
    lamS = PS([lam, one], N, zero)
    z = [PS([x], N, zero) for x in [fstar[i] for i in fidx] + [g[j] for j in gidx]]

    def assemble(z):
        f = [PS([one], N, zero)] + z[:4]
        gg = [None] * 5
        gg[jn] = PS([one], N, zero)
        for c, j in enumerate(gidx):
            gg[j] = z[4 + c]
        return f, gg

    for k in range(1, N):
        f, gg = assemble(z)
        E = core.eight_forms(lamS, f, gg, PS([], N, zero))
        rhs = [zero - e.c[k] for e in E]
        dz = linalg.solve(Jmat, rhs)
        for c in range(8):
            z[c].c[k] = z[c].c[k] + dz[c]
    f, gg = assemble(z)
    E = core.eight_forms(lamS, f, gg, PS([], N, zero))
    out.append(f"branch residual: every form zero through tau^{N - 1}: {all(e.order() is None for e in E)}")
    ZS = PS([], N, zero)
    OS = PS([one], N, zero)
    qL = core.QL(lamS, f, gg, ZS, OS)
    qR = core.QR(lamS, f, gg, ZS, OS)
    out.append(f"ord_tau Q_L = {qL.order()} (leading coefficient {qL.c[qL.order()] if qL.order() is not None else None})")
    out.append(f"ord_tau Q_R = {qR.order()}")
    out.append(f"ord_tau f_5 = {f[4].order()} (leading {f[4].c[f[4].order()] if f[4].order() is not None else None}); "
               f"ord_tau f_4 = {f[3].order()}")
    prod = f[0] * f[4] * gg[0] * gg[4]
    out.append(f"ord_tau f_1 f_5 g_1 g_5 = {prod.order()}  (finite => the branch is not contained in f_1f_5g_1g_5 = 0)")
    cp = core.coupling(f, gg, ZS)
    out.append(f"ord_tau pair(Jf, g) = {cp.order()}")
    return out


def main():
    out = [f"working precision: tau^0 .. tau^{N - 1}"]
    out += analyse(NF([Fr(-1, 2), 1], "h"), "lambda_0 = 1/2")
    out += analyse(NF([1, -18, 84, -132, 66], "a"), "theta_4(lambda_0) = 0, lambda_0 = a")
    print("\n".join(out))


if __name__ == "__main__":
    main()
