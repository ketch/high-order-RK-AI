"""Tests of Theorem F of cert15/NOTES.md for general m, v, I, g' with random data modulo the prime 2^61-1 (own code, all rooted trees).
First method: nested layers of evaluation stages.  Linear system: layer j = 1..N has j stages of order j with random functionals
(Lemma 1 of LOWER); then the last m stages, of order k, at the nodes 1 - node(tau_i).  Here k = p-1-v is the order asked for in (H4)."""
import random
from fractions import Fraction as Q
from math import comb
from numbers15 import make_field
from construct15 import System, Rec, lin, span, pmul, powers, INF
import treetest

p0 = (1 << 61) - 1
F = make_field(p0)
of = F.of


def ev(Pc, x): return lin(list(zip(powers(x, len(Pc) - 1, F), Pc)), F)


def lagr(xs):
    out = []
    for i, x in enumerate(xs):
        f, den = [of(1)], of(1)
        for k, y in enumerate(xs):
            if k != i:
                f, den = pmul(f, [-y, of(1)]), den * (x - y)
        out.append([c / den for c in f])
    return out


def dense(rows, nodes, stages):
    """Y = y0 + J(interpolant of k at the stages)"""
    ls = lagr([nodes[s] for s in stages])
    return [{}] + [{s: l[d] * Q(1, d + 1) for s, l in zip(stages, ls)} for d in range(len(stages))]


def method(n, e, v, m, I, seed, dk=0, newmarks=1, tau_is_mark=False):
    """dk = 1: null rows of order one less than (H4).  Returns A, b, p"""
    rnd = random.Random(seed)
    R = lambda: F(rnd.randrange(1, p0))
    p = n + e + 2
    k = p - 1 - v - dk
    rec = Rec()
    # ---- first method
    A, c = [{}], [of(0)]

    def stage(Pc, x):
        A.append(ev(Pc, x)); c.append(x)
        return len(A) - 1
    Ys, st = [None], [0]
    for j in range(1, n + 1):                         # Ys[j]: dense order j from j stages with errors O(h^j)
        Ys.append(dense(A, c, st))
        if j < n:
            st = [0] + [stage(Ys[j], R()) for _ in range(j)]
    st2 = [0] + [stage(Ys[n - 1], R()) for _ in range(n - 1)]
    other = dense(A, c, st2)                          # another dense output of order n, for the marks
    g = n + 1 - I
    xs = [of(0)] + [R() for _ in range(g - 1)]
    mst = [0] + [None if i <= newmarks else stage(other, xs[i]) for i in range(1, g)]
    tn = [xs[1 + i] if tau_is_mark else R() for i in range(m)]
    tau = [stage(Ys[v - 1], x) for x in tn]           # errors O(h^v), not better
    ls = lagr(xs)
    Y = [dict(r) for r in Ys[n]]
    cor = {i: lin([(of(1), A[mst[i]]), (of(-1), ev(Ys[n], xs[i]))], F) for i in range(1, g) if mst[i] is not None}
    Y = [lin([(of(1), r)] + [(ls[i][d], cor[i]) for i in cor if d < g], F) for d, r in enumerate(Y)]
    for i in range(1, g):
        if mst[i] is None:
            mst[i] = stage(Y, xs[i])
    # ---- linear system
    N = max(e + I, k) if m else e + I
    L = System(F, rec, "linear", False)
    L.A.append({}); L.c.append(of(0)); L.zt.append(of(1))
    E0 = (INF, [of(1)] + [of(0)] * 20, {0: of(1)})
    lay = [[E0]]
    for j in range(1, N + 1):
        lay.append([E0] + [L.add("s", R(), j, [R() for _ in range(j + 1)], lay[j - 1], lay[j - 1]) for _ in range(j)])
    extra = [L.add("x", R(), N, [R() for _ in range(N + 1)], lay[N - 1], lay[N - 1])]
    n1 = len(L.A)
    lastrows = [L.add("last", 1 - tn[m - 1 - i], k, [R() for _ in range(k + 1)], lay[k - 1], lay[k - 1]) for i in range(m)] if m else []
    n2 = len(L.A)

    def row(j, f):
        """row of order j with the functional f on P_j"""
        cf = span([r[1] for r in lay[j]], f, j + 1, rec, F, "row")
        return lin([(x, r[2]) for x, r in zip(cf, lay[j])], F)
    null = lambda r, j: lin([(of(1), r[2]), (of(-1), row(j, r[1][:j + 1]))], F)
    pi = [of(1)]
    for x in xs:
        pi = pmul(pi, [-x, of(1)])
    mom = [sum((pi[i] * Q(1, (i + a + 1) * comb(i + a, a)) for i in range(g + 1)), of(0)) for a in range(N + 1)]
    eps = [null(lastrows[m - 1 - i], k) for i in range(m)]             # eps[i]: 1 at the i-th stage from the end
    rho = lin([(of(1), row(e + I, mom[:e + I + 1])), (R(), null(extra[0], e + I))], F)
    if not tau_is_mark and m:
        assert k >= e + I, "rho needs null rows of order e+I at the last stages"
        rho = lin([(of(1), rho)] + [(R(), x) for x in eps], F)
    Bt = [row(e, [of(int(i == d)) for i in range(e + 1)]) for d in range(e + 1)]
    zero = of(0)
    # ---- joining
    dY = [lin([(of(d), Y[d])], F) for d in range(1, len(Y))]
    Fv = [lin([(of(1), {mst[i]: of(1)}), (of(-1), ev(dY, xs[i]))], F) for i in range(g)]
    Fp = [lin([(ls[i][d], Fv[i]) for i in range(g)], F) for d in range(g)]
    JF = [{}] + [lin([(of(Q(1, d + 1)), Fp[d])], F) for d in range(g)]
    JFm = [lin([(of(Q(1, (i + a + 1) * comb(i + a, a))), r) for i, r in enumerate(JF)], F) for a in range(e + 1)]
    G, eta = [], []
    s0 = len(A)
    for s in range(n2):
        o = n2 - 1 - s
        x = 1 - L.c[o]
        pv, rh = sum((a * b for a, b in zip(pi, powers(x, g, F))), zero), rho.get(o, zero)
        assert (pv.v == 0) == (rh.v == 0), "(H3)"
        z = of(1) if rh.v == 0 else rh / pv
        src = lin([(Bt[a].get(o, zero), JFm[a]) for a in range(e + 1)] + [(L.A[n2 - 1 - i].get(o, zero), G[i]) for i in range(s)], F)
        if s < m:
            me = tau[s]
            eta.append(lin([(z, A[me]), (-z, ev(Y, x)), (of(-1), src)], F))
        else:
            w = lin([(of(1), src)] + [(eps[i].get(o, zero), eta[i]) for i in range(m)], F)
            A.append(lin([(of(1), ev(Y, x)), (1 / z, w)], F)); me = len(A) - 1
        G.append(lin([(z, {me: of(1)}), (-z, ev(dY, x)), (-z, ev(Fp, x))], F))
    assert len(A) == s0 + n2 - m
    b = lin([(of(1), ev(Y, of(1)))] + [(of(Q(1, d + 1)), Fp[d]) for d in range(g)] + [(L.zt[n2 - 1 - s], G[s]) for s in range(n2)], F)
    S = len(A)
    return [[r[j].v if j in r else 0 for j in range(S)] for r in A], [b[j].v if j in b else 0 for j in range(S)], p


def order(A, b, top):
    res = treetest.modp(A, b, top, p0)
    bad = [k for k in res if res[k][1]]
    return (min(bad) - 1, res[min(bad)]) if bad else (top, None)


if __name__ == "__main__":
    print("hypotheses satisfied: expected order p")
    for n, e, v, m, I in [(4, 1, 4, 1, 0), (4, 1, 4, 1, 1), (4, 2, 4, 1, 0), (4, 2, 4, 1, 1), (4, 2, 4, 2, 1), (4, 2, 4, 3, 1), (5, 1, 4, 1, 0),
                          (5, 1, 4, 1, 2), (5, 1, 4, 2, 2), (5, 0, 4, 2, 2), (5, 2, 5, 1, 1), (5, 2, 5, 2, 1), (4, 2, 4, 0, 1), (4, 4, 4, 0, 0)]:
        for seed in (1, 2):
            A, b, p = method(n, e, v, m, I, seed, newmarks=seed)
            o, info = order(A, b, p + 1)
            print(f" n={n} e={e} v={v} m={m} I={I} new marks {seed}: {len(b)} stages, p = {p}, order found {o}, (trees, failing) there {info}", "" if o == p else "  <-- NOT p")
            assert o == p
    print("tau at a mark, rho = 0 there (second case of (H3)):")
    for n, e, v, m, I in [(4, 2, 4, 1, 1), (4, 2, 4, 2, 1), (4, 2, 4, 1, 2), (5, 2, 5, 1, 3)]:
        A, b, p = method(n, e, v, m, I, 3, newmarks=0, tau_is_mark=True)
        o, info = order(A, b, p + 1)
        print(f" n={n} e={e} v={v} m={m} I={I}: p = {p}, order found {o}")
        assert o == p
    print("null rows of order p-2-v only: expected order p-1")
    for n, e, v, m, I in [(4, 1, 4, 1, 0), (4, 2, 4, 1, 0), (4, 2, 4, 2, 0), (5, 1, 4, 1, 1), (5, 2, 5, 1, 0)]:
        A, b, p = method(n, e, v, m, I, 4, dk=1)
        print(f" n={n} e={e} v={v} m={m} I={I}: p = {p}, order found {order(A, b, p)}")
    print("2v < p: expected order 2v")
    for n, e, v, m, I in [(3, 2, 3, 1, 1), (4, 3, 4, 1, 1), (4, 4, 4, 1, 1), (5, 1, 3, 1, 1)]:
        A, b, p = method(n, e, v, m, I, 5)
        print(f" n={n} e={e} v={v} m={m} I={I}: p = {p}, 2v = {2*v}, order found {order(A, b, p)}")
    print("v = n+1 (not allowed in the statement; the proof covers it, with null rows of order e and e <= n):")
    for n, e, v, m, I in [(4, 2, 5, 1, 0), (4, 3, 5, 2, 0), (4, 4, 5, 1, 0), (3, 3, 4, 2, 0)]:
        A, b, p = method(n, e, v, m, I, 6, newmarks=1)
        o, info = order(A, b, p + 1)
        print(f" n={n} e={e} v={v} m={m} I={I}: p = {p}, order found {o}")
        assert o == p
