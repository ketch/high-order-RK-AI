"""Generic nonvanishing of the round-9 pairing determinant h = det[U, M, lU, lM, HU, HM] on the
I-alpha, I-beta and II-alpha source curves: find F_p-rational guarded points of the curve
(p = 1000003) and evaluate h there.  h(point) != 0 mod p implies h is not identically zero on
the curve in characteristic 0.  Own code; vectors as in rows_r9.py."""
import sys, random
import sympy as sp
from sympy.polys.galoistools import gf_from_int_poly, gf_gcd, gf_pow_mod, gf_sub, gf_rem, gf_degree
from sympy.polys.domains import ZZ
from sources import derive, c
from degrees import primitive_vector

p = 1000003
A = [54, -675, 3300, -7425, 7722, -3003]
B = [-(j + 1) * A[j] for j in range(6)]
G = [54 * A[j] + ((j + 2) * A[j + 1] if j + 1 < 6 else 0) for j in range(6)]

def det_mod(Mx):
    n = len(Mx); Mx = [[x % p for x in r] for r in Mx]; det = 1
    for i in range(n):
        piv = next((k for k in range(i, n) if Mx[k][i]), None)
        if piv is None:
            return 0
        if piv != i:
            Mx[i], Mx[piv] = Mx[piv], Mx[i]; det = -det
        det = det * Mx[i][i] % p
        inv = pow(Mx[i][i], p - 2, p)
        for k in range(i + 1, n):
            f = Mx[k][i] * inv % p
            Mx[k] = [(x - f * y) % p for x, y in zip(Mx[k], Mx[i])]
    return det % p

def h_value(Uv, w):
    U = [sum(A[j - 1] * Uv[j - 1] for j in range(1, 7)) % p] + list(Uv)
    M = [0] * 7
    for j in range(1, 7):
        M[j] = (j * w * U[j - 1] - j * U[j]) % p
    M[0] = (w * sum(G[j - 1] * U[j] for j in range(1, 7)) + sum(B[j - 1] * U[j] for j in range(1, 7))) % p
    ell = lambda V: [j * V[j - 1] for j in range(1, 7)]
    Hh = lambda V: [sum(G[j - 1] * V[j] for j in range(1, 7))] + [j * (j - 1) * V[j - 2] for j in range(2, 7)]
    return det_mod([U[1:], M[1:], ell(U), ell(M), Hh(U), Hh(M)])

def modp(q, subs):
    """integer-coefficient polynomial -> coefficient list mod p in remaining variable c"""
    e = sp.Poly(q.as_expr().subs(subs), c)
    return [int(co) % p for co in e.all_coeffs()]

def roots_mod(coeffs):
    f = gf_from_int_poly(coeffs, p)
    xp = gf_pow_mod([1, 0], p, f, p, ZZ)
    g = gf_gcd(f, gf_sub(xp, [1, 0], p, ZZ), p, ZZ)
    return [r for r in range(p) if False] if False else g

st = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
random.seed(seed)
d = derive(st)
x, y = d['x'], d['y']
nums, L, g = primitive_vector(d['mom'], x, y)
P, Q = d['P'], d['Q']
found = 0
for trial in range(40):
    x0 = random.randrange(2, p - 1)
    # R(y) = Res_c(P, Q) at x = x0 by evaluation at 200 values of y and interpolation mod p
    Px = sp.Poly(P.as_expr().subs(x, x0), y, c); Qx = sp.Poly(Q.as_expr().subs(x, x0), y, c)
    Ry = sp.Poly(sp.resultant(sp.Poly(Px.as_expr(), c, y, modulus=p), sp.Poly(Qx.as_expr(), c, y, modulus=p), c), y, modulus=p)
    # rational roots of Ry: gcd with y^p - y, then brute force on its (small) degree via factor_list
    if Ry.is_zero:
        raise SystemExit('Res_c(P,Q) vanishes identically on this fibre')
    f = [int(co) % p for co in Ry.all_coeffs()]
    xp = gf_pow_mod([1, 0], p, f, p, ZZ)
    gg = sp.Poly(gf_gcd(f, gf_sub(xp, [1, 0], p, ZZ), p, ZZ), y, modulus=p)
    if gg.degree() <= 0:
        continue
    for fac, _ in gg.factor_list()[1]:
        if fac.degree() != 1:
            continue
        y0 = int(-fac.all_coeffs()[1] * pow(int(fac.all_coeffs()[0]), p - 2, p)) % p
        pc = sp.Poly(P.as_expr().subs({x: x0, y: y0}), c, modulus=p)
        qc = sp.Poly(Q.as_expr().subs({x: x0, y: y0}), c, modulus=p)
        gc = sp.gcd(pc, qc)
        if gc.degree() != 1:
            continue
        c0 = int(-gc.all_coeffs()[1] * pow(int(gc.all_coeffs()[0]), p - 2, p)) % p
        sub = {x: x0, y: y0}
        if st == 'Ia':
            guards = [x0, y0, x0 - 1, y0 - 1, x0 - y0, c0]
            Tv = y0
        else:
            tn, td = [int(q.as_expr().subs(sub)) % p for q in d['tpair']]
            guards = [y0, tn, td, x0, x0 - 1, c0]
            Tv = tn * pow(td, p - 2, p) % p if td else None
        Lv = int(L.subs(sub)) % p if st != 'Ia' else (x0 * y0) % p
        if any(gv % p == 0 for gv in guards) or Lv == 0:
            continue
        Uv = [int(nu.as_expr().subs(sub)) * pow(c0, j, p) % p for j, nu in enumerate(nums)]
        w = c0 * Tv % p
        hv = h_value(Uv, w)
        print(f'{st}: point ({x},{y},c) = ({x0},{y0},{c0}) mod {p}: guards nonzero, h = {hv}', flush=True)
        found += 1
    if found >= 2:
        break
print(st, 'points tested', found)
