"""Exact rational 7-stage nonnegative methods of order 5 (NOTES, Section 3).

Pattern: b > 0 at stages 1, 3, 5, 7 and b = 0 at stages 2, 4, 6. Notation: d = Ac - c^2/2, e = Ac^2 - c^3/3,
h = Ad, u = bA, psi(t) = t(t^2 - 6t/5 + 3/10) (the cubic with psi(0) = 0 that is orthogonal to 1 and t).
Conditions: quadrature of degree 4; d = 0, e = lam*psi(c), h = mu*psi(c) at stages 3, 5, 7;
u.(cd) = 0, u.(e - lam psi(c)) = 0, u.(h - mu psi(c)) = 0, u.c^3 = 1/20.
Given the nodes, stage 4 and the row of stage 5 (unique), the remaining conditions are linear in the row of stage 7
and in D, E, H = a76*(d6, e6, h6); then the row of stage 6 is a linear system with one free parameter.
Run: python3 order5.py [seconds] [seed]
"""
import sys, time, random
from fractions import Fraction as F
from trees import exact_order
psi = lambda t: t*(t*t - F(6,5)*t + F(3,10))
def affine(M, r):
    """Solution set of M x = r: particular solution and the null vector (nullity must be 1), else None."""
    m, n = len(M), len(M[0]); assert m == n - 1
    M = [list(map(F, row)) + [F(x)] for row, x in zip(M, r)]; piv = []; i = 0
    for j in range(n):
        p = next((k for k in range(i, m) if M[k][j] != 0), None)
        if p is None: continue
        M[i], M[p] = M[p], M[i]; d = M[i][j]; M[i] = [x/d for x in M[i]]
        for k in range(m):
            if k != i and M[k][j] != 0:
                f = M[k][j]; M[k] = [x - f*y for x, y in zip(M[k], M[i])]
        piv.append(j); i += 1
        if i == m: break
    if i < m: return None
    free = next(j for j in range(n) if j not in piv)
    x0 = [F(0)]*n; v = [F(0)]*n; v[free] = F(1)
    for k, j in enumerate(piv): x0[j] = M[k][-1]; v[j] = -M[k][free]
    return x0, v
def interval(x0, v, idx):
    lo, hi = None, None
    for i in idx:
        if v[i] == 0:
            if x0[i] < 0: return None
        else:
            t = -x0[i]/v[i]
            if v[i] > 0: lo = t if lo is None else max(lo, t)
            else: hi = t if hi is None else min(hi, t)
    if lo is None or hi is None or lo > hi: return None
    return lo, hi
def simplest(lo, hi):
    """rational with least denominator in [lo, hi]"""
    if lo == hi: return lo
    f = lo.__floor__()
    if f == lo: return F(f)
    if f + 1 <= hi: return F(f + 1)
    return f + 1/simplest(1/(hi - f), 1/(lo - f))
def dot(a, b): return sum((x*y for x, y in zip(a, b)), F(0))
def triples(D):
    R = sorted({F(n, d) for d in range(2, D+1) for n in range(1, d)}); out = []
    for x in R:
        for y in R:
            if y <= x: continue
            den = 15 - 20*(x+y) + 30*x*y
            if den == 0: continue
            w = (12 - 15*(x+y) + 20*x*y)/den
            if not (y < w <= 1) or w.denominator > 2*D: continue
            b = [None]*4; N = [F(0), x, y, w]
            for k in range(4):   # weights by integrating Lagrange polynomials
                P = [F(1)]
                for j in range(4):
                    if j != k:
                        P = [a - N[j]*c for a, c in zip([F(0)] + P, P + [F(0)])]; P = [q/(N[k]-N[j]) for q in P]
                b[k] = sum(q/(i+1) for i, q in enumerate(P))
            if min(b) >= 0: out.append((x, y, w, b))
    return out
def attempt(rng, T, R):
    c3, c5, c7, bb = rng.choice(T); b = [bb[0], F(0), bb[1], F(0), bb[2], F(0), bb[3]]
    if rng.random() < .3: c5, c7 = c7, c5; b[4], b[6] = b[6], b[4]
    c2 = c3*rng.choice(R); c4, c6 = rng.choice(R), rng.choice(R)
    a42 = rng.choice([F(0), rng.choice(R)]); a43 = rng.choice(R)
    if a42 + a43 > c4: return
    if rng.random() < .5: a42 = c4 - a43
    yield from complete(b, c2, c3, c4, c5, c6, c7, a42, a43)
def complete(b, c2, c3, c4, c5, c6, c7, a42, a43):
    """all methods (end points and one simple inner point of the remaining parameters) with the given data"""
    a32 = c3**2/(2*c2)
    if a32 > c3 or a42 + a43 > c4: return
    d2 = -c2**2/2; e2 = -c2**3/3
    lam = (a32*c2**2 - c3**3/3)/psi(c3); mu = a32*d2/psi(c3)
    d4 = a42*c2 + a43*c3 - c4**2/2; e4 = a42*c2**2 + a43*c3**2 - c4**3/3; h4 = a42*d2
    c = [F(0), c2, c3, c4, c5, c6, c7]; d = [F(0), d2, F(0), d4, F(0)]; h = [F(0), F(0), mu*psi(c3), h4, mu*psi(c5)]
    e = [F(0), e2, lam*psi(c3), e4, lam*psi(c5)]
    # row 5: three equations, unknowns a52, a53, a54 (solved as an affine system with a dummy unknown)
    s5 = affine([[c2, c3, c4, 0], [c2**2, c3**2, c4**2, 0], [d2, 0, d4, 0]], [c5**2/2, c5**3/3 + lam*psi(c5), h[4]])
    if s5 is None or s5[1][3] != 1: return
    r5 = s5[0][:3]
    if min(r5) < 0 or sum(r5) > c5: return
    a3 = [F(0), a32]; a5 = [F(0)] + r5; b3, b5, b7 = b[2], b[4], b[6]
    # unknowns a72..a76, D, E, H
    def part(v): return (b3*dot(a3, v) + b5*dot(a5, v))/b7      # contribution of rows 3 and 5
    cd = [x*y for x, y in zip(c, d)]; es = [x - lam*psi(t) for x, t in zip(e, c)]; hs = [x - mu*psi(t) for x, t in zip(h, c)]
    c3p = [t**3 for t in c]
    M = [[t for t in c[1:6]] + [0, 0, 0], [t**2 for t in c[1:6]] + [0, 0, 0], d[1:5] + [0, 1, 0, 0],
         cd[1:5] + [0, c6, 0, 0], es[1:5] + [-lam*psi(c6), 0, 1, 0], hs[1:5] + [-mu*psi(c6), 0, 0, 1], c3p[1:6] + [0, 0, 0]]
    r = [c7**2/2, c7**3/3 + lam*psi(c7), mu*psi(c7), -part(cd), -part(es), -part(hs), F(1, 20)/b7 - part(c3p)]
    s7 = affine(M, r)
    if s7 is None: return
    x0, v = s7; x0 = x0 + [c7 - sum(x0[:5])]; v = v + [-sum(v[:5])]
    I = interval(x0, v, [0, 1, 2, 3, 4, 8])
    if I is None: return
    for t in {I[0], I[1], simplest(*I), (I[0]+I[1])/2}:
        w = [p + t*q for p, q in zip(x0, v)]
        if w[4] == 0: continue
        d6, e6, h6 = (w[k]/w[4] for k in (5, 6, 7))
        s6 = affine([[c2, c3, c4, c5], [c2**2, c3**2, c4**2, c5**2], [d2, 0, d4, 0]], [d6 + c6**2/2, e6 + c6**3/3, h6])
        if s6 is None: continue
        y0, z = s6; y0 = y0 + [c6 - sum(y0)]; z = z + [-sum(z)]
        J = interval(y0, z, range(5))
        if J is None: continue
        for q in {J[0], J[1], simplest(*J)}:
            r6 = [p + q*g for p, g in zip(y0, z)]
            A = [[F(0)]*7 for _ in range(7)]
            A[1][0] = c2; A[2][1] = a32; A[3][1], A[3][2] = a42, a43; A[4][1:4] = r5; A[5][1:5] = r6[:4]; A[6][1:6] = w[:5]
            for i in range(1, 7): A[i][0] = c[i] - sum(A[i][1:])
            assert min(min(x) for x in A) >= 0
            yield A, b
def write(A, b, name, header):
    with open(name, "w") as f:
        for h in header: f.write("# " + h + "\n")
        for i, r in enumerate(A):
            for j in range(i):
                if r[j] != 0: f.write(f"a {i+1} {j+1} {r[j]}\n")
        for i, v in enumerate(b): f.write(f"b {i+1} {v}\n")
if __name__ == "__main__":
    sec = float(sys.argv[1]) if len(sys.argv) > 1 else 40
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    T = triples(10); R = sorted({F(n, d) for d in range(2, 11) for n in range(1, d)} | {F(1)})
    best = None; t0 = time.time(); n = found = 0
    while time.time() - t0 < sec:
        n += 1
        for A, b in attempt(rng, T, R):
            found += 1; k = max(len(str(x)) for r in A + [b] for x in r)
            nz = sum(x != 0 for r in A for x in r); k = (k, nz)
            if best is None or k < best[0]: best = (k, A, b); print(n, k, [str(sum(r)) for r in A], flush=True)
    print("parameter choices", n, "methods", found)
    k, A, b = best
    for r in A: print([str(x) for x in r])
    print([str(x) for x in b])
    o = exact_order(A, b, 6); print("order, failing trees at the next order, trees:", o); assert o[0] == 5
    assert all(x >= 0 for r in A + [b] for x in r)
    write(A, b, "methods/s7_p5_rational.txt", ["7-stage explicit Runge-Kutta method of order 5, all coefficients nonnegative, rational (order5.py)",
          "all 17 order conditions verified exactly; order 6 fails", "lines: 'a i j value', 'b i value'; entries not listed are zero"])
