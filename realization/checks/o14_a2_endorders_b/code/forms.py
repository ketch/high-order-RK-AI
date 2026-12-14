"""Own definitions of the A2 central forms and the cuts (check o14_a2_endorders_b).

Written from the formulas in the documents only (no cgpt code read or run):
  - pairing B(t^a, t'^b) = a! b! / (a+b+1)!   (t' = 1 - t), i.e. B(u, v) = int_0^1 u v dt;
  - left shape f = sum_{i=1..5} f_i t^i, right shape g = sum_{j=1..5} g_j t'^j;
  - eight central forms B(Op f, g) = 0, Op = L, Lx, LJ, Lx^2, LxJ, J^2, xJ^2, J^3,
    L = x - w, x = multiplication by t, J = integration from 0 (interior/README.md, Branch 3);
  - moments S_i(sh, c) = B(t^i, (t' - c) sh(t')), i = 1..7 (round4.md): I_L uses (g, 1-w),
    I_R uses (f, w); the quartic test Q (round3.md) uses a_i = f_{i+1} and m_i = S_{i+3}/((i+2)(i+3))
    with S = S(g, 1-w).
Polynomials in w are lists of Fractions [c0, c1, ...].
"""
from fractions import Fraction as Fr
from math import factorial, gcd
from functools import reduce


def Bmono(a, b):
    return Fr(factorial(a) * factorial(b), factorial(a + b + 1))


# a polynomial in t with coefficients polynomial in w: dict deg -> list (w-poly)
def padd(p, q):
    r = dict(p)
    for k, v in q.items():
        a = r.get(k, [])
        n = max(len(a), len(v))
        r[k] = [(a[i] if i < len(a) else 0) + (v[i] if i < len(v) else 0) for i in range(n)]
    return r


def op_x(p):
    return {k + 1: v for k, v in p.items()}


def op_J(p):
    return {k + 1: [c / (k + 1) for c in v] for k, v in p.items()}


def op_L(p):  # (t - w) p
    r = op_x(p)
    mw = {k: [Fr(0)] + [-c for c in v] for k, v in p.items()}
    return padd(r, mw)


OPS = [
    lambda p: op_L(p),
    lambda p: op_L(op_x(p)),
    lambda p: op_L(op_J(p)),
    lambda p: op_L(op_x(op_x(p))),
    lambda p: op_L(op_x(op_J(p))),
    lambda p: op_J(op_J(p)),
    lambda p: op_x(op_J(op_J(p))),
    lambda p: op_J(op_J(op_J(p))),
]
OPNAMES = ['L', 'Lx', 'LJ', 'Lx^2', 'LxJ', 'J^2', 'xJ^2', 'J^3']


def pair_with_tprime(p, j):
    """B(p, t'^j) for p a t-polynomial with w-poly coefficients; returns w-poly."""
    out = [Fr(0)] * 3
    for a, v in p.items():
        for e, c in enumerate(v):
            out[e] += c * Bmono(a, j)
    return out


def central_forms_rational():
    """C[k][i][j] = w-poly (len 3) of B(Op_k t^(i+1), t'^(j+1))."""
    C = []
    for op in OPS:
        Ck = []
        for i in range(1, 6):
            p = op({i: [Fr(1)]})
            Ck.append([pair_with_tprime(p, j) for j in range(1, 6)])
        C.append(Ck)
    return C


def lcm(a, b):
    return a * b // gcd(a, b)


def central_forms_int():
    """Each form scaled to a primitive integer form. C[k][i][j][e] ints."""
    C = central_forms_rational()
    out = []
    for Ck in C:
        den = 1
        for row in Ck:
            for wp in row:
                for c in wp:
                    den = lcm(den, c.denominator)
        ints = [[[int(c * den) for c in wp] for wp in row] for row in Ck]
        cont = 0
        for row in ints:
            for wp in row:
                for c in wp:
                    cont = gcd(cont, c)
        out.append([[[c // cont for c in wp] for wp in row] for row in ints])
    return out


def moment_coeffs(i):
    """S_i(sh, c) = sum_j sh_j (alpha_ij - c beta_ij): returns lists alpha, beta (Fractions), j = 1..5."""
    al = [Bmono(i, j + 1) for j in range(1, 6)]
    be = [Bmono(i, j) for j in range(1, 6)]
    return al, be


if __name__ == '__main__':
    import json, sys
    C = central_forms_int()
    # cross-check against an existing independent regeneration (data file of check o14_a2_quartic_b2)
    if len(sys.argv) > 1:
        d = json.load(open(sys.argv[1]))
        ok = True
        for k in range(8):
            for i in range(5):
                for j in range(5):
                    a = C[k][i][j] + [0] * (3 - len(C[k][i][j]))
                    b = d['forms'][k][i][j]
                    if a != b:
                        ok = False
        print('forms equal to', sys.argv[1], ':', ok)
        # constant sections satisfy all eight forms identically in w
        Cr = central_forms_rational()
        for cs in d['constant_sections']:
            f = [Fr(x) for x in cs['f']]
            g = [Fr(x) for x in cs['g']]
            res = []
            for k in range(8):
                v = [Fr(0)] * 3
                for i in range(5):
                    for j in range(5):
                        for e in range(3):
                            v[e] += f[i] * g[j] * Cr[k][i][j][e]
                res.append(all(x == 0 for x in v))
            print('constant section', cs['side'], cs['j'], 'all forms vanish identically:', all(res))
    for k in range(8):
        print(OPNAMES[k], 'w-degree', max(max([e for e, c in enumerate(wp) if c != 0], default=-1) for row in C[k] for wp in row))
