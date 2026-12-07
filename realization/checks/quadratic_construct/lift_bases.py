"""Exact characteristic-0 ranks of the starting systems, over Q (Butcher), Q(sqrt21) (Cooper-Verner) and the degree-8 field of
Stepanov's method, compared with the ranks modulo P.  What has to be equal for lifting: rank X_j and rank (X_j|H_j) for all j used,
since the rows of order j are the annihilator of F_j.  Field elements: tower of quadratic extensions over Fraction."""
import sys, time
from fractions import Fraction as Q
from core import *
import lib
def add(x, y, l): return x + y if l == 0 else (add(x[0], y[0], l - 1), add(x[1], y[1], l - 1))
def neg(x, l): return -x if l == 0 else (neg(x[0], l - 1), neg(x[1], l - 1))
def isz(x, l): return x == 0 if l == 0 else isz(x[0], l - 1) and isz(x[1], l - 1)
def mul(x, y, l):
    if l == 0: return x * y
    if isz(x, l) or isz(y, l): return zero(l)
    m = l - 1; a, b = x; c, d = y
    return (add(mul(a, c, m), mul(mul(b, d, m), SQ[m], m), m), add(mul(a, d, m), mul(b, c, m), m))
def zero(l): return Q(0) if l == 0 else (zero(l - 1), zero(l - 1))
def lift(q, l): return Q(q) if l == 0 else (lift(q, l - 1), zero(l - 1))
def up(x, i, l):                             # element x of level i as an element of level l
    while i < l: x = (x, zero(i)); i += 1
    return x
def invf(x, l):
    if l == 0: return 1 / x
    m = l - 1; a, b = x; N = add(mul(a, a, m), neg(mul(mul(b, b, m), SQ[m], m), m), m); assert not isz(N, m)
    i = invf(N, m); return (mul(a, i, m), neg(mul(b, i, m), m))
SQ = []
def methods(name):
    global SQ
    if name == "butcher": SQ = []; A, b = lib.butcher67(); return [[Q(x) for x in r] for r in A], 0
    if name == "cv":
        SQ = [Q(21)]
        class F:                             # thin wrapper for the data function
            def __init__(s, v): s.v = v
            def __add__(s, o): return F(add(s.v, o.v, 1))
            def __mul__(s, o): return F(mul(s.v, o.v, 1))
        A, b = lib.cooper_verner(F((Q(0), Q(1))), lambda a, d: F((Q(a, d), Q(0))))
        return [[x.v if isinstance(x, F) else lift(0, 1) for x in r] for r in A], 1
    # level 1: r7, level 2: r3, level 3: alpha, alpha^2 = (7+2 r7)/21
    SQ = [Q(7), (Q(3), Q(0)), ((Q(1, 3), Q(2, 21)), (Q(0), Q(0)))]; L = 3
    r7 = up((Q(0), Q(1)), 1, 3); r3 = up((zero(1), lift(1, 1)), 2, 3); al = (zero(2), lift(1, 2))
    r21 = mul(r3, r7, 3); be = mul(r21, invf(mul(lift(21, 3), al, 3), 3), 3)
    assert mul(be, be, 3) == up((Q(1, 3), Q(-2, 21)), 1, 3)
    g = [lift(1, 3), r3, r7, r21, al, be, mul(r7, al, 3), mul(r7, be, 3)]; vv = []
    for l in open(os.path.join(ROOT, "data", "stepanov15_order10.txt")):
        if l.strip():
            q = [int(x) for x in l.split()]; e = zero(3)
            for x, y in zip(q[:8], g): e = add(e, mul(lift(Q(x, q[8]), 3), y, 3), 3)
            vv.append(e)
    n = 15; a = vv[30:]; A = [[zero(3)] * n for _ in range(n)]; k = 0
    for i in range(n):
        for j in range(i): A[i][j] = a[k]; k += 1
    return A, 3
class Ech:
    """reduced echelon form over the field, pivots at first nonzero position"""
    def __init__(s, l): s.l = l; s.R = {}
    def add(s, v):
        l = s.l
        for p in sorted(s.R):
            if not isz(v[p], l):
                f = neg(v[p], l); v = [x if isz(y, l) else add(x, mul(f, y, l), l) for x, y in zip(v, s.R[p])]
        p = next((i for i, x in enumerate(v) if not isz(x, l)), None)
        if p is None: return None
        i = invf(v[p], l); v = [mul(i, x, l) for x in v]
        for q in s.R:
            if not isz(s.R[q][p], l):
                f = neg(s.R[q][p], l); s.R[q] = [x if isz(y, l) else add(x, mul(f, y, l), l) for x, y in zip(s.R[q], v)]
        s.R[p] = v; return v
def clos(A, kmax, l):
    n = len(A); L = kmax + 2; c = []
    for r in A:
        t = zero(l)
        for x in r: t = add(t, x, l)
        c.append(t)
    E = Ech(l); E.add([lift(1, l)] * n + [lift(1, l)] + [zero(l)] * (L - 1)); out = [dict(E.R)]
    for j in range(kmax):
        for v in list(E.R.values()):
            S, H = v[:n], v[n:]; a = []
            for i in range(n):
                t = zero(l)
                for m in range(i):
                    if not isz(A[i][m], l) and not isz(S[m], l): t = add(t, mul(A[i][m], S[m], l), l)
                a.append(t)
            E.add(a + [zero(l)] + [mul(lift(Q(1, d + 1), l), x, l) for d, x in enumerate(H[:-1])])
            E.add([mul(x, y, l) for x, y in zip(c, S)] + [zero(l)] + list(H[:-1]))
        out.append(dict(E.R))
    return out
if __name__ == "__main__":
    for spec in sys.argv[1:]:
        nm, m = spec.split("@"); m = int(m); t = time.time(); A, l = methods(nm); n = len(A)
        R = clos(A, m, l)[m]; pv = sorted(p for p in R if p < n)
        # earliest independent coordinates: rref of the stage parts alone
        X = Ech(l)
        for v in R.values(): X.add(list(v[:n]))
        pv = sorted(X.R); B = []
        for i in pv:
            row = []
            for k_ in pv:
                t0 = zero(l)
                for s in range(i):
                    if not isz(A[i][s], l): t0 = add(t0, mul(A[i][s], X.R[k_][s], l), l)
                row.append(t0)
            B.append(row)
        kk = int(os.environ.get("EXTRA", "4")) + {"butcher": 3, "cv": 4, "stepanov": 5}[nm]
        ex = clos(B, kk, l); nb = len(B); ex = [(sum(p < nb for p in r), len(r)) for r in ex]
        Bp, pvp = compress(base_method(nm)[0], m); md = [(sum(q < len(Bp) for q in pq), len(pq)) for _, pq in closure(Bp, kk)]
        print(f"{spec}: rows {[p+1 for p in pv]}; (rank X_j, rank(X_j|H_j)) j=0..{kk} exact {ex}; mod P equal: {ex == md and pvp == pv}; "
              f"dim Lambda_j {[j + 1 - (s - x) for j, (x, s) in enumerate(ex)]} [{time.time()-t:.1f}s]", flush=True); assert ex == md and pvp == pv
