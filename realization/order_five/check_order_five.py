#!/usr/bin/env python3
"""Exact checks for NOTE.md (order five needs six explicit stages; relaxed problem).

Run:  python3 check_order_five.py      (sympy only, one core, a few seconds)

Notation as in NOTE.md.  A: strictly lower triangular; C: lower triangular, A*1 = C*1;
b: output row; word: string in 'A','C' applied to the unit vector, rightmost letter first.
Every claim is an assert; any failure stops the script.
"""
from fractions import Fraction as Fr
from itertools import product

import sympy as sp

R = sp.Rational
x, y = sp.symbols("x y")


def words(n):
    return ["".join(w) for k in range(n + 1) for w in product("AC", repeat=k)]


def exact(w):
    """Integral over [0,1] of the word applied to 1 (A: integration from 0, C: times t)."""
    d, v = 0, R(1)
    for l in reversed(w):
        d += 1
        if l == "A":
            v /= d
    return v / (d + 1)


assert exact("AC") == R(1, 6) and exact("CA") == R(1, 3) and exact("AAAA") == R(1, 120)


def zero(M):
    return all(sp.expand(e) == 0 for e in M)


def apply_word(w, A, C, v):
    for l in reversed(w):
        v = ((A if l == "A" else C) * v).applyfunc(sp.expand)
    return v


def caterpillar_residuals(A, C, b, u, p):
    return {w: sp.together(sp.expand((b * apply_word(w, A, C, u))[0] - exact(w))) for w in words(p - 1)}


def rank(M):
    return M.applyfunc(sp.expand).rank(simplify=True)


def count_data(A, C, b, u):
    """E_2, V_1, h_1, z of the dimension count."""
    Y = sp.eye(A.rows) - C
    c = C * u
    assert zero(c - A * u)
    E2 = sp.Matrix.hstack(u, c, C * c, A * c)
    h1 = b * A - b * Y
    h2 = 2 * b * Y * A - b * Y * Y
    V1 = sp.Matrix.vstack(h1, h1 * A, h1 * Y, h2).applyfunc(sp.expand)
    assert zero(V1 * E2), "V_1 must annihilate E_2"
    return dict(E2=E2, V1=V1, h1=h1.applyfunc(sp.expand), h2=h2.applyfunc(sp.expand),
                z=(A * c - C * c / 2).applyfunc(sp.expand))


# ---------------------------------------------------------------------------
# 1. Truncated polynomial model and the Krylov normal form of the relaxed problem
# ---------------------------------------------------------------------------
def krylov_A_b(p):
    J = sp.zeros(p)
    for k in range(p - 1):
        J[k + 1, k] = R(1, k + 1)
    return J, sp.Matrix([[R(1, k + 1) for k in range(p)]])


def unit(p):
    return sp.Matrix([1] + [0] * (p - 1))


for p in range(2, 9):
    J, b = krylov_A_b(p)
    T = sp.Matrix(p, p, lambda i, j: 1 if i == j + 1 else 0)
    assert all(r == 0 for r in caterpillar_residuals(J, T, b, unit(p), p).values())
    c = T * unit(p)
    if p >= 3:
        assert zero(J * c - T * c / 2)                     # defect z vanishes in the model
print("1. K[t]/(t^p) realizes all caterpillar conditions, p = 2..8, with z = 0")


def relaxed_solution(p):
    """All C solving the relaxed problem at s = p in the normal form (A,b,u) = (J, int, 1)."""
    J, b = krylov_A_b(p)
    C = sp.zeros(p)
    C[1, 0] = 1                                            # C*1 = A*1 = t
    d = sp.symbols(f"c2:{p + 1}")
    off = []
    for j in range(1, p):
        C[j, j] = d[j - 1]
        for k in range(j + 1, p):
            off.append(sp.Symbol(f"g{k}_{j}"))
            C[k, j] = off[-1]
    # words ending in C repeat those ending in A
    W = [w for w in words(p - 1) if w.endswith("A")]
    res = lambda w, M: sp.expand((b * apply_word(w, J, M, unit(p)))[0] - exact(w))
    assert all(res("A" * k, C) == 0 for k in range(p))
    lin = [res(w, C) for w in W if w.count("C") == 1]
    assert all(sp.Poly(e, *d, *off).total_degree() <= 1 for e in lin)
    if off:
        sol = sp.solve(lin, off, dict=True)
        assert len(sol) == 1 and set(sol[0]) == set(off)   # off-diagonal part determined by diagonal
        C = C.subs(sol[0])
        assert all(sp.expand(e.subs(sol[0])) == 0 for e in lin)
    rest = [r for r in (res(w, C) for w in W if w.count("C") > 1) if r != 0]
    expected = [d[i] * (d[j] - 1) for i in range(p - 1) for j in range(i + 2, p - 1)]
    if expected:
        G = sp.groebner(rest, *d, order="grevlex", domain="QQ")
        H = sp.groebner(expected, *d, order="grevlex", domain="QQ")
        assert all(G.contains(e) for e in expected) and all(H.contains(e) for e in rest)
    else:
        assert not rest
    return C, d


for p in range(3, 8):
    relaxed_solution(p)
    print(f"2. p = s = {p}: C is fixed by its diagonal; remaining ideal = <c_i (c_j - 1): 2 <= i, i+2 <= j <= {p}>")

C5, d5 = relaxed_solution(5)
c2, c3, c4, c5 = d5
assert C5 == sp.Matrix([
    [0, 0, 0, 0, 0],
    [1, c2, 0, 0, 0],
    [0, 1 - 5 * c2 / 2, c3, 0, 0],
    [0, 5 * c2 / 6, 1 - 5 * c3 / 3, c4, 0],
    [0, 5 * c2 / 8, 5 * c3 / 12, 1 - 5 * c4 / 4, c5]])
J5, b5 = krylov_A_b(5)
U5 = unit(5)


def Cof(*diag):
    M = C5.subs(dict(zip(d5, map(sp.sympify, diag))), simultaneous=True)
    assert all(r == 0 for r in caterpillar_residuals(J5, M, b5, U5, 5).values())
    return M


PLANES = {"I": (0, 0, x, y), "II": (0, x, y, 1), "III": (x, y, 1, 1)}
# the three planes are the whole zero set of c2(c4-1), c2(c5-1), c3(c5-1)
ideal = [c2 * (c4 - 1), c2 * (c5 - 1), c3 * (c5 - 1)]
I1, I2, I3 = [c2, c3], [c2, c5 - 1], [c4 - 1, c5 - 1]
for q in (I1, I2, I3):
    Gq = sp.groebner(q, *d5, domain="QQ")
    assert all(Gq.contains(e) for e in ideal)
Gi = sp.groebner(ideal, *d5, domain="QQ")
assert all(Gi.contains(sp.expand(e1 * e2 * e3)) for e1 in I1 for e2 in I2 for e3 in I3)

# ---------------------------------------------------------------------------
# 3. Defects and the dimension count on each plane
# ---------------------------------------------------------------------------
want = {"I": (3, 2, 0), "II": (3, 1, 1), "III": (4, 0, 1)}
for name, diag in PLANES.items():
    q = count_data(J5, Cof(*diag), b5, U5)
    e5 = sp.Matrix([0, 0, 0, 0, 1])
    extra = 0
    if zero(q["h1"]):
        extra = rank(sp.Matrix.hstack(q["E2"], e5)) - rank(q["E2"])
        assert zero(q["V1"] * e5)
    got = (rank(q["E2"]), rank(q["V1"]), extra)
    assert got == want[name] and sum(got) == 5
    assert zero(q["z"]) == (name != "III")
    print(f"3. plane {name}: diag = (0,{','.join(map(str, diag))}), dim E2, dim V1, extra = {got}, "
          f"z = {list(q['z'])}, h1 = {[sp.factor(e) for e in q['h1']]}, h2 = {[sp.factor(e) for e in q['h2']]}")


# ---------------------------------------------------------------------------
# 4. Jordan structure
# ---------------------------------------------------------------------------
def jordan_blocks(M):
    """{eigenvalue: sorted block sizes} for a rational lower triangular matrix."""
    n, out, dd = M.rows, {}, [M[i, i] for i in range(M.rows)]
    for lam in set(dd):
        N, rk, P = M - lam * sp.eye(n), [n], sp.eye(n)
        for _ in range(dd.count(lam) + 1):
            P = P * N
            rk.append(P.rank())
        ge = [rk[i] - rk[i + 1] for i in range(len(rk) - 1)]   # number of blocks of size > i
        sizes = []
        for i in range(len(ge) - 1):
            sizes += [i + 1] * (ge[i] - ge[i + 1])
        assert sum(sizes) == dd.count(lam)
        out[lam] = sorted(sizes, reverse=True)
    return out


# c2 = 0: block at node 0 from the leading 2x2 block; c4 = c5 = 1: block at node 1 from the trailing one
assert C5[:2, :2].subs(c2, 0) == sp.Matrix([[0, 0], [1, 0]])
assert C5[3:, 3:].subs({c4: 1, c5: 1}) == sp.Matrix([[1, 0], [-R(1, 4), 1]])


def nil_rank(M):
    return sum(k - 1 for v in jordan_blocks(M).values() for k in v)


# Repeated nodes: the locus where a repeated eigenvalue has two independent eigenvectors
one_block = []       # points with a repeated node that still have a single 2x2 block
for name, diag in PLANES.items():
    M = Cof(*diag)
    for sub in ({x: 0}, {x: 1}, {y: 0}, {y: 1}, {y: x}):
        D = M.subs(sub)
        free = list(D.free_symbols)[0]
        dd = [D[i, i] for i in range(5)]
        for lam in {l for l in dd if dd.count(l) > 1}:
            N = (D - lam * sp.eye(5)).applyfunc(sp.expand)
            g = 0
            for i in range(5):
                for j in range(5):
                    g = sp.gcd(g, sp.expand(N.minor(i, j)))
            for r in sp.roots(sp.Poly(g, free)) if g.has(free) else []:
                pt = tuple(sp.sympify(e).subs(sub).subs(free, r) for e in diag)
                jb = jordan_blocks(Cof(*pt))
                if sum(k - 1 for v in jb.values() for k in v) == 1:
                    one_block.append(pt)
                print(f"4. plane {name}: derogatory point (0,{','.join(map(str, pt))}), blocks {jb}")
assert set(one_block) == {(0, 1, R(3, 5), 1), (0, R(3, 5), R(3, 5), 1), (0, R(3, 5), 0, 1),
                          (R(2, 5), 0, 1, 1), (1, R(2, 5), 1, 1), (R(2, 5), R(2, 5), 1, 1)}
assert jordan_blocks(Cof(0, R(9, 20), R(3, 5), 1)) == {0: [2], R(9, 20): [1], R(3, 5): [1], 1: [1]}
assert jordan_blocks(Cof(R(1, 4), R(1, 2), 1, 1)) == {0: [1], R(1, 4): [1], R(1, 2): [1], 1: [2]}
assert jordan_blocks(Cof(0, 0, R(1, 3), R(1, 2)))[0] == [3]
assert jordan_blocks(Cof(0, 0, 0, 0)) == {0: [5]}
assert jordan_blocks(Cof(0, R(1, 2), 1, 1)) == {0: [2], R(1, 2): [1], 1: [2]}
print("4. one 2x2 Jordan block suffices; it sits at node 0 (c2 = 0) or node 1 (c4 = c5 = 1)")

# p = 6, 7: with h leading zeros and k trailing ones the nilpotent part has rank >= (h-1)+(k-1) = p-4
for p in (6, 7):
    Cp, dp = relaxed_solution(p)
    for h in range(1, p - 1):
        k = p - 2 - h
        vals = [0] * (h - 1) + [R(1, 3), R(3, 7)] + [1] * k
        M = Cp.subs(dict(zip(dp, vals)))
        assert all(M[i + 1, i] != 0 for i in range(h - 1))
        assert all(M[p - 1 - i, p - 2 - i] != 0 for i in range(k - 1))
        want_rank = (h - 1) + max(k - 1, 0)
        assert nil_rank(M) == want_rank
        if k >= 1:
            assert want_rank == p - 4
        else:
            assert want_rank == p - 3
print("4. p = s = 6, 7: sampled patterns 0^h,a,b,1^k have nilpotent part of rank p-4 (k >= 1)")


# ---------------------------------------------------------------------------
# 5. Confluent tableaux: value/derivative coordinates, all 17 trees
# ---------------------------------------------------------------------------
def trees(n):
    """Rooted trees with n vertices as sorted tuples of children."""
    if n == 1:
        return [()]
    out = set()

    def rec(left, maxt, cur):
        if left == 0:
            out.add(tuple(sorted(cur)))
            return
        for k in range(1, left + 1):
            for t in trees(k):
                rec(left - k, None, cur + [t])
    rec(n - 1, None, [])
    return sorted(out)


ALL5 = [t for n in range(1, 6) for t in trees(n)]
assert [len(trees(n)) for n in range(1, 6)] == [1, 1, 2, 4, 9]
size = lambda t: 1 + sum(map(size, t))


def gamma(t):
    g = size(t)
    for s in t:
        g *= gamma(s)
    return g


def failing_trees(A, b, one, mul):
    def phi(t):
        v = one
        for s in t:
            v = mul(v, A * phi(s))
        return v
    return [t for t in ALL5 if sp.simplify((b * phi(t))[0] - R(1, gamma(t))) != 0]


def had(v, w):
    return v.multiply_elementwise(w)


def mul0(v, w):            # coordinates (value, derivative) at 0, then three values
    m = had(v, w)
    m[1] = v[0] * w[1] + v[1] * w[0]
    return m


def mul1(v, w):            # three values, then (value, derivative) at 1
    m = had(v, w)
    m[4] = v[3] * w[4] + v[4] * w[3]
    return m


def to_confluent(diag, kind):
    """Coordinates of f(C)1 -> (f(0), f'(0), f(x), f(y), f(1)) or (f(0), f(x), f(y), f(1), f'(1))."""
    C = Cof(*diag)
    K = sp.Matrix.hstack(*[C ** k * U5 for k in range(5)])
    assert K.det() != 0
    ev = lambda a: [sp.sympify(a) ** k for k in range(5)]
    der = lambda a: [0] + [k * sp.sympify(a) ** (k - 1) for k in range(1, 5)]
    if kind == 0:
        rows = [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], ev(diag[1]), ev(diag[2]), ev(1)]
    else:
        rows = [[1, 0, 0, 0, 0], ev(diag[0]), ev(diag[1]), ev(1), der(1)]
    G = sp.Matrix(rows) * K.inv()
    assert all(sp.simplify(G[i, j]) == 0 for i in range(5) for j in range(i + 1, 5))   # G keeps the flag
    Gi = G.inv()
    return [(M).applyfunc(sp.simplify) for M in (G * J5 * Gi, G * C * Gi, b5 * Gi, G * U5)]


A0, Cc0, b0, one0 = to_confluent((0, R(9, 20), R(3, 5), 1), 0)
assert A0[2, 0] == R(9, 20) and A0[2, 1] == R(81, 800)
assert Cc0 == sp.Matrix([[0, 0, 0, 0, 0], [1, 0, 0, 0, 0], [0, 0, R(9, 20), 0, 0], [0, 0, 0, R(3, 5), 0], [0, 0, 0, 0, 1]])
# entries of Zhang's limiting Hermite scheme (erk-near-order-three-fixed-stages, eqs. (3)-(4), r = 2)
uu, vv = R(9, 20), R(3, 5)
assert A0[3, 2] == vv ** 3 / (3 * uu ** 2) and A0[4, 2] == -1 / (3 * uu ** 2)
assert b0[2] == 0 and b0[3] * vv ** 2 == R(5, 24) and b0[4] == R(1, 8)
assert failing_trees(A0, b0, one0, mul0) == []
print("5. merged pair at 0, nodes (0,0,9/20,3/5,1): all 17 trees of order <= 5 hold")
print("   A =", A0.tolist(), " b =", list(b0))
A1, Cc1, b1, one1 = to_confluent((R(1, 4), R(1, 2), 1, 1), 1)
assert Cc1 == sp.Matrix([[0, 0, 0, 0, 0], [0, R(1, 4), 0, 0, 0], [0, 0, R(1, 2), 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 1, 1]])
f1 = failing_trees(A1, b1, one1, mul1)
print("5. merged pair at 1, nodes (0,1/4,1/2,1,1): failing trees of order <= 5:", f1)
print("   A =", A1.tolist(), " b =", list(b1))
# plane III in general: the only non-caterpillar tree is b.((Ac)*(Ac)) = 1/20
Cg = Cof(x, y, 1, 1)
Kg = sp.Matrix.hstack(*[Cg ** k * U5 for k in range(5)])
Ac = J5 * Cg * U5                                                # Ac = f(C)1
coef = (Kg.adjugate() * Ac).applyfunc(sp.expand)                 # coefficients of det(Kg) * f
prod, v = sp.zeros(5, 1), Ac
for k in range(5):
    prod += coef[k] * v
    v = (Cg * v).applyfunc(sp.expand)
quad = sp.factor(sp.cancel(sp.expand((b5 * prod)[0]) / sp.factor(Kg.det()) - R(1, 20)))
print("   det of (1, C1, ..., C^4 1) on plane III:", sp.factor(Kg.det()))
print("5. plane III: residual of the one non-caterpillar tree =", quad)

assert sp.cancel(quad + x**2*(5*y - 2)*(40*x*y - 15*x - 15*y + 6)
                 / (48*(5*x - 2)*(10*x*y - 5*x - 5*y + 3)**2)) == 0
assert f1 == [(((),), ((),))]
A2, _, b2, one2 = to_confluent((R(1, 4), R(2, 5), 1, 1), 1)
assert failing_trees(A2, b2, one2, mul1) == []
print("5. merged pair at 1, nodes (0,1/4,2/5,1,1): all 17 trees of order <= 5 hold")

# Fehlberg's two-derivative method, HNW I Table 13.1 with m = 2 (y0', y0'' and three evaluations)
m, th = 2, R(3, 5)
cs = [sp.Integer(1), th, sp.Integer(1)]
ah = [[0, 0, 0], [th ** m / (m + 3), 0, 0], [-R(1, m + 1), R(2, m + 1) / th ** m, 0]]
bh = [0, R(m + 3, 2 * (m + 1) * (m + 2)) / th ** m, R(1, 2 * (m + 2))]


def fehl_row(a, t):     # t f0 + t^2/2 f0' + sum a_j (f_j - f0 - c_j f0')
    return [t - sum(a), t ** 2 / 2 - sum(aj * cj for aj, cj in zip(a, cs))] + list(a)


AF = sp.Matrix([[0] * 5, [1, 0, 0, 0, 0]] + [fehl_row(a, t) for a, t in zip(ah, cs)])
bF = sp.Matrix([fehl_row(bh, sp.Integer(1))])
oneF = sp.Matrix([1, 0, 1, 1, 1])
CF = sp.diag(0, 0, *cs)
CF[1, 0] = 1
assert failing_trees(AF, bF, oneF, mul0) == []
assert all(r == 0 for r in caterpillar_residuals(AF, CF, bF, oneF, 5).values())
GF = sp.Matrix.hstack(*[sp.factorial(k) * AF ** k * oneF for k in range(5)])
assert GF.inv() * CF * GF == Cof(0, 1, R(3, 5), 1) and GF.inv() * AF * GF == J5
print("5. Fehlberg's method with m = 2 has order 5 and is the relaxed solution (0,0,1,3/5,1)")

# ---------------------------------------------------------------------------
# 6. Line-by-line checks of the three proofs for a general lower triangular C
# ---------------------------------------------------------------------------
As = sp.Matrix(5, 5, lambda i, j: sp.Symbol(f"a{i+1}{j+1}") if i > j else 0)
Cs = sp.Matrix(5, 5, lambda i, j: sp.Symbol(f"C{i+1}{j+1}") if i >= j else 0)
bs = sp.Matrix([sp.symbols("b1:6")])
ones = sp.ones(5, 1)
Cs[0, 0] = 0
for i in range(1, 5):                                   # impose C1 = A1 through the first column
    Cs[i, 0] = sum(As[i, :]) - sum(Cs[i, 1:])
cv = As * ones
assert zero(Cs * ones - cv)
a21, a54, a43, a32 = As[1, 0], As[4, 3], As[3, 2], As[2, 1]
I = sp.eye(5)
Y = I - Cs
dg = [Cs[i, i] for i in range(5)]
ev0 = lambda e: sp.expand(e) == 0
# tall tree
assert ev0((bs * As ** 4 * ones)[0] - bs[4] * a54 * a43 * a32 * a21)
# textbook: second entry of the defect
z = As * cv - Cs * cv / 2
assert ev0(z[0]) and ev0(z[1] + dg[1] * a21 / 2)
# textbook, step 1: g = b A^2 - (1/2) b A Y vanishes at stage 5; its stage-4 entry
g = bs * As ** 2 - bs * As * Y / 2
assert ev0(g[4]) and ev0(g[3] + bs[4] * a54 * (1 - dg[3]) / 2)
assert ev0((bs * As * Cs)[4]) and ev0((bs * As)[4])
# textbook, step 2: g' = (bA - bY)(C - C55)
gp = (bs * As - bs * Y) * (Cs - dg[4] * I)
assert ev0(gp[4]) and ev0(gp[3].subs(Cs[3, 3], 1) - bs[4] * a54 * (1 - dg[4]))
# textbook, step 3
last = (bs * Y * As ** 2 * cv)[0].subs({Cs[3, 3]: 1, Cs[4, 4]: 1})
assert ev0(last + bs[4] * Cs[4, 3] * (As ** 2 * cv)[3])
assert exact("AAA") - exact("CAAA") == R(1, 120)
# the products in U V are fixed by caterpillar conditions: g, g' kill c, Cc, z in the exact model
ell = lambda *terms: sum(co * exact(w) for co, w in terms)
for suf, zc in (("A", 0), ("CA", 0)):
    assert ell((1, "AA" + suf), (-R(1, 2), "A" + suf), (R(1, 2), "AC" + suf)) == 0
    for pre in ("", "C"):
        assert ell((1, "A" + pre + suf), (-1, pre + suf), (1, "C" + pre + suf)) == 0
assert sp.Matrix([[exact("AA"), exact("ACA")], [exact("ACA"), exact("ACCA")]]).det() != 0
assert [exact("AA"), exact("ACA"), exact("ACCA")] == [R(1, 6), R(1, 12), R(1, 20)]
# Butcher 2009, s = 5: rows supported on stages <= 3, columns on stages >= 3
Bs = [bs * As ** 2, bs * (Cs - dg[4] * I) * As, bs * (Cs - dg[4] * I) * (Cs - dg[3] * I)]
assert all(ev0(r[k]) for r in Bs for k in (3, 4))
assert all(ev0(v[k]) for v in (As * cv, (Cs - dg[1] * I) * cv) for k in (0, 1))


# Zhang: PQ = JL for the windows (2,4), (3,5), (2,5), and what the exact moments give
def window(i, mm):
    beta = 120 * bs * As ** (5 - mm)
    e = As ** (i - 1) * ones
    F = Cs - dg[i - 1] * I
    if mm == i + 3:
        F = F * (Cs - dg[i] * I)
    D = Cs - dg[mm - 1] * I
    P = beta * As ** (mm - i) * e
    Q, Jm, L = beta * D * F * e, beta * As * F * e, beta * D * As ** (mm - i - 1) * e
    return sp.expand(P[0] * Q[0] - Jm[0] * L[0])


def window_exact(i, mm):
    t = sp.Symbol("t")
    a, bb, dd = dg[i - 1], dg[i], dg[mm - 1]
    weight = 120 * (1 - t) ** (5 - mm) / sp.factorial(5 - mm)
    L0 = lambda f: sp.integrate(sp.expand(weight * f), (t, 0, 1))
    In = lambda f: sp.integrate(sp.expand(f), (t, 0, t))
    e = t ** (i - 1) / sp.factorial(i - 1)
    F = (t - a) if mm == i + 2 else (t - a) * (t - bb)
    Ap = e
    for _ in range(mm - i - 1):
        Ap = In(Ap)
    P, Q, Jm, L = L0(In(Ap)), L0((t - dd) * F * e), L0(In(F * e)), L0((t - dd) * Ap)
    assert P == 1
    return sp.expand(Jm * L - Q)


assert window(2, 4) == 0 and window(3, 5) == 0 and window(2, 5) == 0
D2, D3, D4, D5 = dg[1:]
assert ev0(window_exact(2, 4) - 5 * D2 * (D4 - 1))
assert ev0(window_exact(3, 5) - 5 * D3 * (D5 - 1))
assert ev0(window_exact(2, 5) + 5 * (D5 - 1) * (8 * D2 * D3 - 2 * (D2 + D3)))
zl = (bs * (Cs - I) * As ** 3 * ones)[0].subs({Cs[3, 3]: 1, Cs[4, 4]: 1})
assert ev0(zl - bs[4] * Cs[4, 3] * (As ** 3 * ones)[3])
print("6. every line of the three proofs checked for general lower triangular C")

# 2x2 determinants used in the dimension-count lemma
assert R(1, 2) * R(1, 4) - R(1, 3) ** 2 != 0
assert R(1, 6) * R(1, 20) - R(1, 12) ** 2 != 0


# ---------------------------------------------------------------------------
# 7. Positive controls: genuine (5,6) methods
# ---------------------------------------------------------------------------
def tableau(rows, b):
    n = len(b)
    A = sp.zeros(n)
    for i, r in enumerate(rows):
        for j, e in enumerate(r):
            A[i + 1, j] = R(e)
    return A, sp.Matrix([[R(e) for e in b]])


NYS = tableau([["1/3"], ["4/25", "6/25"], ["1/4", "-3", "15/4"], ["2/27", "10/9", "-50/81", "8/81"],
               ["2/25", "12/25", "2/15", "8/75", "0"]], ["23/192", "0", "125/192", "0", "-27/64", "125/192"])
DP = tableau([["1/5"], ["3/40", "9/40"], ["44/45", "-56/15", "32/9"],
              ["19372/6561", "-25360/2187", "64448/6561", "-212/729"],
              ["9017/3168", "-355/33", "46732/5247", "49/176", "-5103/18656"]],
             ["35/384", "0", "500/1113", "125/192", "-2187/6784", "11/84"])
for name, (A, b), wanted in (("Kutta-Nystrom", NYS, (4, 2, 0)), ("Dormand-Prince", DP, (4, 1, 1))):
    one = sp.ones(6, 1)
    assert failing_trees(A, b, one, had) == []
    q = count_data(A, sp.diag(*(A * one)), b, one)
    extra = 0
    if zero(q["h1"]):
        e6 = sp.Matrix([0] * 5 + [1])
        assert zero(q["V1"] * e6)
        extra = rank(sp.Matrix.hstack(q["E2"], e6)) - rank(q["E2"])
    got = (rank(q["E2"]), rank(q["V1"]), extra)
    assert got == wanted and sum(got) == 6
    print(f"7. {name} (5,6): c6 = {sum(A[5, :])}, dim E2, dim V1, extra = {got}, total 6")


# ---------------------------------------------------------------------------
# 8. A single fully prescribed Hankel block: max of a + d + rank is p; plain rank at most ceil(p/2)
# ---------------------------------------------------------------------------
def frank(M):
    M = [[Fr(int(e.p), int(e.q)) for e in r] for r in M]
    r = 0
    for c in range(len(M[0]) if M else 0):
        piv = next((i for i in range(r, len(M)) if M[i][c]), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(r + 1, len(M)):
            if M[i][c]:
                f = M[i][c] / M[r][c]
                M[i] = [s - f * t for s, t in zip(M[i], M[r])]
        r += 1
    return r


for p in range(2, 8):
    best, plain = 0, 0
    for V in range(p):
        for a in range(p - V):
            for d in range(V + 1):
                pre = [w for w in words(p - 1 - V) if w.count("A") >= a]
                suf = [w for w in words(V) if w.count("A") >= d]
                r = frank([[exact(u + v) for v in suf] for u in pre])
                assert r >= 1 and r <= V - d + 1
                best = max(best, a + d + r)
                if a == d == 0:
                    plain = max(plain, r)
    assert best == p and plain == (p + 1) // 2
print("8. single Hankel blocks, p = 2..7: max(a+d+rank) = p, max rank = ceil(p/2)")

# 9. Values of the count ceil(3p/2) - 2
assert [-(-3 * p // 2) - 2 for p in range(5, 10)] == [6, 7, 9, 10, 12]
print("9. count at p = 5..9: 6, 7, 9, 10, 12\nALL CHECKS PASSED")
