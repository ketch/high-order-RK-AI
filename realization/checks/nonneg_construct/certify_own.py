"""Existence of exact nonnegative methods next to the stored ones, by a method different from nonneg/construct/certify.py:
x -> x - B G(x) on the box |x - x0| <= rho, with an exact enclosure of the Jacobian on the whole box (no second derivatives).
Every equation is f - g, f and g polynomials with nonnegative coefficients, and the box lies in x > 0. So f, g and all their derivatives
increase in every variable, and on the box  f'(lo) - g'(hi) <= (f-g)' <= f'(hi) - g'(lo). All comparisons are between integers.
usage: python3 certify_own.py p methodfile startfile [control]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
import rk
from rk import N, D, BY, size, dens, Point
def setup(fn, start, p):
    s, L, free, x = rk.read(fn); d = json.loads(open(start).readline()); assert d['s'] == s and d['p'] == p and d['L'] == [L[i] for i in range(2, s+1)]
    q = {i: max(1, (p - 1 - L[i]) // 2) for i in L}; q.update({int(k): v for k, v in d.get('q', {}).items()})
    rk.check_pattern(s, L, x); E, nT = rk.reduced_equations(s, p, L, q); V = sorted(k for k in x if k not in free)
    return s, L, q, free, x, E, nT, V
def box_test(s, x, V, E, rho=10 ** (D - 40), rhs=None):
    assert len(E) == len(V), "system is not square"; assert min(x[v] for v in V) > rho
    lo = dict(x); hi = dict(x)
    for v in V: lo[v] -= rho; hi[v] += rho
    P0, Pl, Ph = Point(s, x), Point(s, lo), Point(s, hi); n = len(V); deg = [size(t) for _, t in E]
    G = []
    for k, e in enumerate(E):
        f, g = P0.fg(e); G.append(Fr(f - g, N ** deg[k]) + (rhs or {}).get(k, 0))
    J0 = np.zeros((n, n)); Jl, Jh = [], []
    for k, e in enumerate(E):
        fl, gl = Pl.dfg(e, V); fh, gh = Ph.dfg(e, V); m = N ** (deg[k] - 1)
        # outward rounding to multiples of 10^-60
        Jl.append([(a - b) * 10 ** 60 // m for a, b in zip(fl, gh)]); Jh.append([-((b - a) * 10 ** 60 // m) for a, b in zip(fh, gl)])
        J0[k] = [float(a) / 1e60 for a in Jl[-1]]
    S = 10 ** 24; Bf = np.linalg.inv(J0); B = [[int(Fr(float(v)) * S) for v in r] for r in Bf]
    eta = max(abs(sum(b * g for b, g in zip(r, G))) for r in B) / S
    q = 0
    Jl = np.array(Jl, dtype=object); Jh = np.array(Jh, dtype=object)
    for i, r in enumerate(B):
        bp = np.array([max(v, 0) for v in r], dtype=object); bm = np.array([min(v, 0) for v in r], dtype=object)
        l = bp.dot(Jl) + bm.dot(Jh); h = bp.dot(Jh) + bm.dot(Jl); u = S * 10 ** 60; tot = 0
        for j in range(n):
            one = u if i == j else 0; tot += max(abs(one - l[j]), abs(one - h[j]))
        q = max(q, Fr(int(tot), u))
    r = Fr(rho, N); ok = eta + q * r <= r and q < 1
    return ok, float(eta), float(q), Pl, Ph
def orders(p, Pl, Ph):
    """exact enclosures of gamma(t) b.Phi_t - 1 on the box; returns (largest width for |t| <= p, all contain 0?, number of failures at p+1)"""
    wid = 0; inside = True; fail = 0
    for n in range(1, p + 2):
        for t in BY[n]:
            l, one = Pl.fg((0, t)); h, _ = Ph.fg((0, t))
            if n <= p: inside &= l <= one <= h; wid = max(wid, Fr(h - l, one))
            else: fail += l > one or h < one
    return float(wid), inside, fail
if __name__ == "__main__":
    p = int(sys.argv[1]); s, L, q, free, x, E, nT, V = setup(sys.argv[2], sys.argv[3], p)
    print(f"p {p} stages {s}: equations (T) {nT} (S) {len(E)-nT}, unknowns {len(V)}, fixed {len(free)}, least positive entry {min(x.values())/N:.2e}")
    ok, eta, qq, Pl, Ph = box_test(s, x, V, E); w, ins, fail = orders(p, Pl, Ph)
    print(f"  contraction proved: {ok}  eta {eta:.1e}  max |1 - B G'| on the box {qq:.1e}")
    print(f"  all trees |t| <= {p}, evaluated directly: 0 in every enclosure: {ins}, widest {w:.1e}; conditions of order {p+1} that fail on the whole box: {fail} of {len(BY[p+1])}")
    assert ok and ins and fail > 0
    print("  negative controls:")
    y = dict(x); y[V[3]] += 10 ** (D - 30); r = box_test(s, y, V, E)[:2]; print("   one unknown changed by 1e-30:", r); assert not r[0]
    y = dict(x); f = sorted(free)[0]; y[f] += 10 ** (D - 30); r = box_test(s, y, V, E)[:2]; print("   one fixed decimal changed by 1e-30:", r); assert not r[0]
    r = box_test(s, x, V, E, rhs={nT - 1: Fr(1, 10 ** 30)})[:2]; print("   right-hand side of the last (T) equation changed by 1e-30:", r); assert not r[0]
    y = dict(x); z = next(('a', i, j) for i in range(3, s + 1) for j in range(2, i) if L[j] > L[i] + 1); y[z] = N // 1000
    try: rk.check_pattern(s, L, y); raise SystemExit("pattern control failed")
    except AssertionError: print("   entry", z, "outside the pattern: rejected")
    # a repeated equation in place of another one: the Jacobian is singular, so the test must fail
    try: r = box_test(s, x, V, E[:-1] + [E[0]])[:3]
    except np.linalg.LinAlgError: r = (False, 'singular matrix')
    print("   one equation replaced by a copy of another:", r); assert not r[0]
