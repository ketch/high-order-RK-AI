"""Positive control for the reduction of s4 (exact over Q(lambda_0)).

Run the same Lyapunov-Schmidt reduction along each of the ten constant sections (f_d, t^(d-6)) and (t^(d-6), f_d),
7 <= d <= 11, of lem:aac-central(b)/prop:rank6. The multiplicity k of the section as a component of Z (the first
s-power with a nonzero coefficient phi_k) should agree with the multiplicities 1,1,2,2,3,3,4,4,5,5 that the note
attaches to these ten pencil roots (quoted; checked in F233). We also print the factors of phi_k: their roots are
the nodes lambda_0 at which another branch of Z meets the section (for d = 11, left monomial: 2 lambda_0 - 1, s4).
The chart: f normalized at its last nonzero coefficient, g at its first nonzero coefficient; s = the first
coordinate whose 7x7 complementary block (with one row dropped) is invertible over Q(lambda_0).
"""
import sys
from fractions import Fraction as Fr
from sympy import QQ, factor_list, Matrix, Symbol, Poly
from sympy.polys.fields import field
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import core
import linalg

KF, l = field("l", QQ)
ZK, OK = KF(0), KF(1)
NS = 8


def tensor():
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


def reduce_section(fsec, gsec):
    fsec = [KF(c) for c in fsec]
    gsec = [KF(c) for c in gsec]
    jf = max(i for i in range(5) if fsec[i] != 0)
    jg = min(j for j in range(5) if gsec[j] != 0)
    fsec = [c / fsec[jf] for c in fsec]
    gsec = [c / gsec[jg] for c in gsec]
    assert all(bil(k, fsec, gsec) == 0 for k in range(8))
    fidx = [i for i in range(5) if i != jf]
    gidx = [j for j in range(5) if j != jg]
    coords = [("f", i) for i in fidx] + [("g", j) for j in gidx]
    cols = []
    for kind, i in coords:
        e = [ZK] * 5
        e[i] = OK
        cols.append([bil(k, e, gsec) if kind == "f" else bil(k, fsec, e) for k in range(8)])
    J0 = [[cols[c][k] for c in range(8)] for k in range(8)]
    rk = linalg.rank(J0)                     # exact over the field Q(lambda_0)
    choice = None
    for i0 in range(8):
        for r0 in range(8):
            rows = [k for k in range(8) if k != r0]
            cc = [c for c in range(8) if c != i0]
            B = [[J0[k][c] for c in cc] for k in rows]
            if linalg.rank(B) == 7:
                choice = (i0, r0, rows, cc, B)
                break
        if choice:
            break
    if choice is None:
        return rk, None, None, None
    i0, r0, rows, cc, B = choice
    # exact inverse over Q(lambda_0): solve B x = e_b for each b
    cols_inv = [linalg.solve(B, [OK if a == b else ZK for a in range(7)]) for b in range(7)]
    Binv = [[cols_inv[b][a] for b in range(7)] for a in range(7)]
    Bm = Matrix([[x.as_expr() for x in row] for row in B])
    Z = [[(fsec[coords[c][1]] if coords[c][0] == "f" else gsec[coords[c][1]])] + [ZK] * (NS - 1) for c in range(8)]
    Z[i0][1] = OK

    def fg(j):
        fv = [ZK] * 5
        gv = [ZK] * 5
        if j == 0:
            fv[jf] = OK
            gv[jg] = OK
        for c, (kind, i) in enumerate(coords):
            (fv if kind == "f" else gv)[i] = Z[c][j]
        return fv, gv

    def form_coeff(k, j):
        s = ZK
        for a in range(j + 1):
            fa, _ = fg(a)
            _, gb = fg(j - a)
            s += bil(k, fa, gb)
        return s

    for j in range(1, NS):
        rhs = [form_coeff(k, j) for k in rows]
        for a in range(7):
            corr = ZK
            for b in range(7):
                corr += Binv[a][b] * rhs[b]
            Z[cc[a]][j] -= corr
    assert all(form_coeff(k, j) == 0 for k in rows for j in range(NS))
    phi = [form_coeff(r0, j) for j in range(NS)]
    kk = next((j for j in range(NS) if phi[j] != 0), None)
    blockdet = KF(Bm.det(method="berkowitz"))
    return rk, kk, (factor_list(phi[kk].numer.as_expr()) if kk is not None else None), factor_list(blockdet.numer.as_expr())


def main():
    fds = {7: [1, -14, 56, -84, 42], 8: [1, -16, 72, -120, 66], 9: [1, -18, 90, -165, 99],
           10: [1, -20, 110, -220, 143], 11: [1, -22, 132, -286, Fr(1001, 5)]}
    out = [f"s-adic precision s^0..s^{NS - 1}"]
    for d, fd in fds.items():
        mono = [0] * 5
        mono[d - 7] = 1
        for name, fs, gs in [(f"(f_{d}, t^{d - 6})", fd, mono), (f"(t^{d - 6}, f_{d})", mono, fd)]:
            rk, k, fac, bd = reduce_section(fs, gs)
            out.append(f"{name}: Jacobian rank along the section {rk}; multiplicity k = {k} (expected {d - 6}); "
                       f"phi_k numerator factors: {fac}; 7x7 block det numerator: {bd}")
    print("\n".join(out))


if __name__ == "__main__":
    main()
