"""Step 3b. The branch of X through (lambda_0, f, g) = (1/2, t^5, g_11), exact over Q.

The section (f, g) = (t^5, g_11), g_11 = (1, -22, 132, -286, 1001/5), satisfies the eight equations for every
lambda_0, and the 8x8 Jacobian in the chart f_5 = g_1 = 1 has rank 7 at every point of it (s3), so Z is not
reduced along it. Local reduction (Lyapunov-Schmidt, exact):
  coordinates z = (f_1, f_2, f_3, f_4, g_2, g_3, g_4, g_5); section z_sec;
  choose one coordinate s = z_{i0} - z_sec,i0 and seven of the eight equations (rows P) whose 7x7 Jacobian block in
  the other seven coordinates is invertible over Q(lambda_0) AND at lambda_0 = 1/2;
  solve those seven equations for the other coordinates as power series in s with coefficients in Q(lambda_0)
  (implicit function theorem; the coefficients are rational functions regular at 1/2);
  phi(lambda_0, s) = the remaining equation along that solution.
Then the complete local ring of Z at the point is Q[[tau, s]]/(phi(1/2 + tau, s)) (tau = lambda_0 - 1/2).
phi = s^k psi with k the multiplicity of the section; the other branches through the point are the branches of
psi = 0. We compute the Newton polygon of psi at (0,0), its branches, and the order of Q_L on each branch in the
branch's uniformizer, together with the orders of f_1, g_5 etc. (to show the branch is on X by lem:aac-central(b)).
"""
import sys
import itertools
from fractions import Fraction as Fr
from sympy import QQ, factor_list, Poly, Symbol, Rational
from sympy.polys.fields import field
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import core
from core import PS

NS = int(sys.argv[1]) if len(sys.argv) > 1 else 14       # s-adic precision of the reduction
LAM0 = Fr(1, 2)

KF, l = field("l", QQ)
ZK = KF(0)
OK = KF(1)
GSEC = [Fr(1), Fr(-22), Fr(132), Fr(-286), Fr(1001, 5)]
FSEC = [Fr(0), Fr(0), Fr(0), Fr(0), Fr(1)]


def tensor():
    """T[k][i][j] in Q[l]: coefficient of f_{i+1} g_{j+1} in the k-th central form."""
    T = [[[None] * 5 for _ in range(5)] for _ in range(8)]
    for i in range(5):
        for j in range(5):
            ei = [ZK] * 5
            ei[i] = OK
            ej = [ZK] * 5
            ej[j] = OK
            E = core.eight_forms(l, ei, ej, ZK)
            for k in range(8):
                T[k][i][j] = E[k]
    return T


T = tensor()


def bil(k, fv, gv):
    s = ZK
    for i in range(5):
        if fv[i] == 0:
            continue
        for j in range(5):
            if gv[j] == 0:
                continue
            s += T[k][i][j] * fv[i] * gv[j]
    return s


def at_half(r):
    """value of a rational function in l at l = 1/2 (exact; raises if pole)."""
    num = Poly(r.numer.as_expr(), Symbol("l"))
    den = Poly(r.denom.as_expr(), Symbol("l"))
    dv = den.eval(Rational(1, 2))
    if dv == 0:
        raise ZeroDivisionError("pole at 1/2")
    return Fr(int((num.eval(Rational(1, 2)) / dv).p), int((num.eval(Rational(1, 2)) / dv).q))


def ord_half(r):
    if r == 0:
        return None
    num = Poly(r.numer.as_expr(), Symbol("l"))
    den = Poly(r.denom.as_expr(), Symbol("l"))
    lin = Poly(2 * Symbol("l") - 1, Symbol("l"))
    o = 0
    while num.rem(lin).is_zero:
        num = num.quo(lin)
        o += 1
    od = 0
    while den.rem(lin).is_zero:
        den = den.quo(lin)
        od += 1
    return o - od


def taylor_half(r, n):
    """Taylor coefficients of r(1/2 + tau), tau^0..tau^{n-1}, exact."""
    L = Symbol("l")
    num = Poly(r.numer.as_expr(), L).compose(Poly(L + Rational(1, 2), L))
    den = Poly(r.denom.as_expr(), L).compose(Poly(L + Rational(1, 2), L))
    nc = [Fr(int(c.p), int(c.q)) for c in reversed(num.all_coeffs())]
    dc = [Fr(int(c.p), int(c.q)) for c in reversed(den.all_coeffs())]
    return (PS(nc, n, Fr(0)) / PS(dc, n, Fr(0))).c


def compose(coeffs, tau_s, n):
    """sum_i coeffs[i] tau(s)^i, tau(s) with zero constant term; truncated at s^n."""
    out = PS([], n, Fr(0))
    pw = PS([Fr(1)], n, Fr(0))
    for c in coeffs:
        if pw.order() is None:
            break
        out = out + pw * c
        pw = pw * tau_s
    return out


def main():
    out = [f"s-adic precision: s^0 .. s^{NS - 1}"]
    # Jacobian along the section, over Q(l)
    names = ["f1", "f2", "f3", "f4", "g2", "g3", "g4", "g5"]
    cols = []
    for i in range(4):
        e = [0] * 5
        e[i] = 1
        cols.append([bil(k, e, GSEC) for k in range(8)])
    for j in range(1, 5):
        e = [0] * 5
        e[j] = 1
        cols.append([bil(k, FSEC, e) for k in range(8)])
    J0 = [[cols[c][k] for c in range(8)] for k in range(8)]
    # verify the section: all eight forms vanish identically
    out.append(f"section satisfies the eight equations identically in lambda_0: "
               f"{all(bil(k, FSEC, GSEC) == 0 for k in range(8))}")
    # choose s-coordinate and rows
    choice = None
    for i0 in range(8):
        for r0 in range(8):
            rows = [k for k in range(8) if k != r0]
            cc = [c for c in range(8) if c != i0]
            B = [[J0[k][c] for c in cc] for k in rows]
            from sympy import Matrix
            Bm = Matrix([[b.as_expr() for b in row] for row in B])
            d = Bm.det(method="berkowitz")
            if d == 0:
                continue
            dr = KF(d)
            try:
                v = at_half(dr)
            except ZeroDivisionError:
                continue
            if v != 0:
                choice = (i0, r0, B, dr)
                break
        if choice:
            break
    i0, r0, B, dr = choice
    out.append(f"s = {names[i0]} (minus its section value); seven rows solved: all but form {r0 + 1}; "
               f"7x7 block determinant = {dr} (value at 1/2: {at_half(dr)})")
    rows = [k for k in range(8) if k != r0]
    cc = [c for c in range(8) if c != i0]
    from sympy import Matrix
    Bm = Matrix([[b.as_expr() for b in row] for row in B])
    Binv = Bm.inv(method="LU")
    Binv = [[KF(Binv[a, b]) for b in range(7)] for a in range(7)]

    # series z_j (coefficient of s^j) for each coordinate, in Q(l)
    zsec = [Fr(0)] * 4 + GSEC[1:]
    Z = [[KF(zsec[c])] + [ZK] * (NS - 1) for c in range(8)]
    Z[i0][1] = OK

    def fg_coeff(j):
        fv = [Z[c][j] for c in range(4)] + [OK if j == 0 else ZK]
        gv = [OK if j == 0 else ZK] + [Z[c][j] for c in range(4, 8)]
        return fv, gv

    def form_coeff(k, j):
        s = ZK
        for a in range(j + 1):
            fa, _ = fg_coeff(a)
            _, gb = fg_coeff(j - a)
            s += bil(k, fa, gb)
        return s

    for j in range(1, NS):
        rhs = [form_coeff(k, j) for k in rows]          # with unknown z_j currently 0 (except s)
        for a in range(7):
            corr = ZK
            for b in range(7):
                corr += Binv[a][b] * rhs[b]
            Z[cc[a]][j] = Z[cc[a]][j] - corr
    # check the seven rows vanish to precision
    chk = all(form_coeff(k, j) == 0 for k in rows for j in range(NS))
    out.append(f"seven solved rows vanish through s^{NS - 1}: {chk}")
    # regularity at 1/2 of all coefficients
    reg = True
    for c in range(8):
        for j in range(NS):
            try:
                at_half(Z[c][j])
            except ZeroDivisionError:
                reg = False
    out.append(f"all coordinate coefficients regular at lambda_0 = 1/2: {reg}")
    phi = [form_coeff(r0, j) for j in range(NS)]
    k = next(j for j in range(NS) if phi[j] != 0)
    out.append(f"phi_j = coefficient of s^j of the remaining form: zero identically for j < {k}")
    L = Symbol("l")
    for j in range(k, NS):
        nl = factor_list(phi[j].numer.as_expr())
        out.append(f"  phi_{j}: ord at 1/2 = {ord_half(phi[j])}; numerator factors (deg, mult): "
                   f"{[(Poly(fct, L).degree(), m) for fct, m in nl[1]]}; "
                   f"linear/quadratic factors: {[(fct, m) for fct, m in nl[1] if Poly(fct, L).degree() <= 2]}")
    # Newton polygon of psi = sum_{j>=k} phi_j s^{j-k} at (tau, s) = (0, 0)
    pts = [(ord_half(phi[j]), j - k) for j in range(k, NS) if phi[j] != 0]
    out.append(f"Newton polygon points (ord_tau, ord_s) of psi: {pts}")

    a0 = ord_half(phi[k])
    out.append(f"psi(tau, 0) = phi_{k}(1/2 + tau) has order {a0} in tau")
    assert a0 == 1, "this script handles the smooth case psi_tau(0,0) != 0 only"
    # smooth: tau = tau(s); compute exactly. psi is known modulo s^(NS-k), so tau(s) and everything on the
    # branch is known modulo s^n with n = NS - k.
    n = NS - k
    out.append(f"precision on the branch: s^0 .. s^{n - 1}")
    tay = {j: taylor_half(phi[j], n) for j in range(k, NS)}
    d1 = tay[k][1]
    tau = PS([Fr(0)], n, Fr(0))
    for i in range(1, n):
        # evaluate psi(tau(s), s) mod s^{i+1} with current tau (tau_i = 0) and correct
        val = PS([], n, Fr(0))
        sp_pow = PS([Fr(1)], n, Fr(0))
        for j in range(k, NS):
            val = val + compose(tay[j][:n], tau, n) * sp_pow
            sp_pow = sp_pow * PS([Fr(0), Fr(1)], n, Fr(0))
        c = val.c[i]
        tau.c[i] = tau.c[i] - c / d1
    out.append(f"branch: tau(s) = lambda_0 - 1/2 = {[str(c) for c in tau.c[:8]]} ... ; ord_s tau = {tau.order()}")
    # f, g along the branch as series in s (uniformizer)
    sser = PS([Fr(0), Fr(1)], n, Fr(0))
    coords = []
    for c in range(8):
        ser = PS([], n, Fr(0))
        sp_pow = PS([Fr(1)], n, Fr(0))
        for j in range(NS):
            ser = ser + compose(taylor_half(Z[c][j], n), tau, n) * sp_pow
            sp_pow = sp_pow * sser
        coords.append(ser)
    one = PS([Fr(1)], n, Fr(0))
    f = coords[:4] + [one]
    g = [one] + coords[4:]
    lamS = PS([LAM0], n, Fr(0)) + tau
    E = core.eight_forms(lamS, f, g, PS([], n, Fr(0)))
    out.append(f"eight forms along the branch vanish through s^{n - 1}: {all(e.order() is None for e in E)}")
    out.append(f"orders in s: f_1 {f[0].order()}, f_2 {f[1].order()}, f_3 {f[2].order()}, f_4 {f[3].order()}; "
               f"g_5 - 1001/5: {(g[4] - Fr(1001, 5)).order()}")
    prod = f[0] * f[4] * g[0] * g[4]
    out.append(f"ord_s f_1 f_5 g_1 g_5 = {prod.order()} (finite => branch not in f_1f_5g_1g_5 = 0, so it lies on X)")
    qL = core.QL(lamS, f, g, PS([], n, Fr(0)), one)
    out.append(f"ord_s Q_L on the branch = {qL.order()}; leading coefficient {qL.c[qL.order()] if qL.order() is not None else None}")
    qR = core.QR(lamS, f, g, PS([], n, Fr(0)), one)
    out.append(f"ord_s Q_R on the branch = {qR.order()}")
    cp = core.coupling(f, g, PS([], n, Fr(0)))
    out.append(f"ord_s pair(Jf, g) = {cp.order()}")
    # Q_L on the section itself
    qsec = core.QL(l, FSEC, GSEC, ZK, OK)
    out.append(f"Q_L on the section (t^5, g_11) as a function of lambda_0: {qsec}")
    print("\n".join(out))


if __name__ == "__main__":
    main()
