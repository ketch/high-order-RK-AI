"""Tests of the sorried statements with a GOrd (or Cat) hypothesis: WP2 Reduce, WP3 Cat.toGen,
WP7 annihilation and block lemmas, and the core implications of WP9 case_i / case_ii.

Method 1 ("span test", all small N including N = 0, 1, 2): for fixed (m, n, p, N), sample random
data (satisfying the extra structural hypotheses of the lemma, e.g. d 0 = 0), compute the
hypothesis residuals R_w = dot N b (actG a c w d) - lamG m w * catMom n (|w|+m) (|w|+2 <= p) and
each conclusion residual R'. If R' is a constant linear combination of the R_w (checked on more
samples than there are hypotheses, mod P), then GOrd implies the conclusion for every data point,
so the statement is true for these parameters. A failure of this test is NOT by itself a
counterexample (the implication could hold for a non-linear reason, or vacuously); failures are
listed and examined separately (Method 2 and by hand).

Method 2 ("direct test", large N): construct points of GOrd m n p N by solving the (linear in b)
system for random c, d, a, and check the conclusion exactly (mod P).

Usage: python3 checkgen_gord.py [pmax]   (log: checkgen_gord.log)"""
import random
import sys
import time
from collections import OrderedDict

from checkgen_engine import *

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
rng = random.Random(4242)
RES = OrderedDict()


def rec(name, ok, info=""):
    r = RES.setdefault(name, [0, 0, []])
    if ok:
        r[0] += 1
    else:
        r[1] += 1
        if len(r[2]) < 5:
            r[2].append(info)


def gres(m, n, p, N, c, d, a, b):
    """GOrd residuals, safe when N exceeds the available length (never happens here)."""
    return gord_residuals(m, n, p, N, c, d, a, b)


# ---------- conclusions: each returns dict key -> residual ----------

def C_peel(m, n, p, N, c, d, a, b):
    return gres(m, n + 1, tsub(p, 1), tsub(N, 1), c, d, a, peelB(a, N, b))


def C_shiftD(m, n, p, N, c, d, a, b):
    return gres(m + 1, n, tsub(p, 1), N, c, mulA(a, d), a, b)


def C_shift(m, n, p, N, c, d, a, b):
    return gres(m + 1, n, tsub(p, 1), tsub(N, 1), shV(1, c), shV(1, mulA(a, d)), shT(1, a), shV(1, b))


def C_weight(m, n, p, N, c, d, a, b):
    return gres(m, n + 1, tsub(p, 1), N, c, d, a, weightB(c, n, b))


def C_scale(m, n, p, N, c, d, a, b):
    return gres(m + 1, n, tsub(p, 1), N, c, scaleD(c, m, d), a, b)


def C_dropFirst(m, n, p, N, c, d, a, b):
    return gres(m, n, p, tsub(N, 1), shV(1, c), shV(1, d), shT(1, a), shV(1, b))


def C_dropLast(m, n, p, N, c, d, a, b):
    return gres(m, n, p, tsub(N, 1), c, d, a, b)


def C_pad(m, n, p, N, c, d, a, b):
    c2 = [c[i] if i < N else rng.randrange(P) for i in range(len(c))]
    return gres(m, n, p, N + 1, c2, d, a, cut(N, b))


def C_peel_iter(l):
    def f(m, n, p, N, c, d, a, b):
        return gres(m, n + l, tsub(p, l), tsub(N, l), c, d, a, bPow(a, N, b, l))
    return f


def C_shift_iter(l):
    def f(m, n, p, N, c, d, a, b):
        Ad = iterA(a, l, d)
        return gres(m + l, n, tsub(p, l), tsub(N, l), shV(l, c), shV(l, Ad), shT(l, a), shV(l, b))
    return f


def C_delta(m, n, p, N, c, d, a, b):
    out = {}
    if p >= 3:
        dv = deltaV(a, c, m, d)
        for w in words(p - 3):
            out[w] = dot(N, b, actG(a, c, w, dv))
    return out


def C_eps(m, n, p, N, c, d, a, b):
    out = {}
    if p >= 4:
        ev = epsV(a, c, m, d)
        for w in words(p - 4):
            out[w] = dot(N, b, actG(a, c, w, ev))
    return out


def C_beta(m, n, p, N, c, d, a, b):
    out = {}
    if p >= 4:
        br = betaRow(a, c, N, n, b)
        for w in words(p - 4):
            out[w] = dot(N, br, actG(a, c, w, d))
    return out


def C_gamma(m, n, p, N, c, d, a, b):
    out = {}
    if p >= 3:
        gr = gammaRow(a, c, N, n, b)
        for w in words(p - 3):
            out[w] = dot(N, gr, actG(a, c, w, d))
    return out


def fact_inv(k):
    return inv(factorial(k))


def blocks(pair):
    """Block lemmas pair{1,2,3}_{UL,UR,LL,LR}: residuals LHS - RHS for all index values allowed
    by the length hypothesis."""
    def f(m, n, p, N, c, d, a, b):
        out = {}
        if pair == 1:
            S = list(range(tsub(N, 1)))
            Uq = lambda i: U1q(a, c, N, b, i)
            Ur = lambda t: U1r(a, c, N, n, b, t)
            Vq = lambda j: V1q(a, c, d, j)
            Vr = lambda t: V1r(a, c, m, d, t)
            UL = lambda i, j: fact_inv(m) * catMom(n + 1, i + j + m) % P
        elif pair == 2:
            S = [k for k in range(N) if k != 0]
            Uq = lambda i: U2q(a, c, N, b, i)
            Ur = lambda t: U2r(a, c, N, n, b, t)
            Vq = lambda j: V2q(a, c, d, j)
            Vr = lambda t: V2r(a, c, m, d, t)
            UL = lambda i, j: fact_inv(m + 1) * catMom(n, i + j + (m + 1)) % P
        else:
            S = [k for k in range(N) if k != 1]
            Uq = lambda i: U2q(a, c, N, b, i)
            Ur = lambda t: U2r(a, c, N, n, b, t)
            Vq = lambda j: V3q(a, c, d, j)
            Vr = lambda t: V3r(a, c, m, d, t)
            UL = lambda i, j: fact_inv(m) * catMom(n, i + j + (m + 1)) % P
        pr = lambda x, y: sum(x[k] * y[k] for k in S) % P
        for i in range(p):
            for j in range(p):
                if i + j + 3 <= p:
                    out[f"UL{i},{j}"] = (pr(Uq(i), Vq(j)) - UL(i, j)) % P
                if i + j + 4 <= p:
                    out[f"UR{i},{j}"] = pr(Uq(i), Vr(j))
                    out[f"LL{i},{j}"] = pr(Ur(i), Vq(j))
                if i + j + 5 <= p:
                    out[f"LR{i},{j}"] = pr(Ur(i), Vr(j))
        return out
    return f


def C_case_i_core(m, n, p, N, c, d, a, b):
    # Lemma 3.8 then delete the first stage twice (c 0 = c 1 = 0):
    # GOrd (m+1) n (p-1) (N-2) (shV 2 c) (shV 2 (scaleD c m d)) (shT 2 a) (shV 2 b)
    return gres(m + 1, n, tsub(p, 1), tsub(N, 2), shV(2, c), shV(2, scaleD(c, m, d)), shT(2, a), shV(2, b))


def C_case_ii_core(m, n, p, N, c, d, a, b):
    # Lemma 3.7 then delete the last stage twice (c (N-2) = c (N-1) = 1)
    return gres(m, n + 1, tsub(p, 1), tsub(N, 2), c, d, a, weightB(c, n, b))


def C_toGen_dummy(*args):
    return {}


# constraint kind -> function modifying the sampled data in place
def k_free(N, c, d, a, b):
    pass


def k_d0(N, c, d, a, b):
    d[0] = 0


def k_bLast(N, c, d, a, b):
    b[tsub(N, 1)] = 0


def k_c1(N, c, d, a, b):
    c[1] = 0


def k_c01(N, c, d, a, b):
    c[0] = 0
    c[1] = 0


def k_cLast2(N, c, d, a, b):
    c[tsub(N, 2)] = 1
    c[tsub(N, 1)] = 1


LEMMAS = [
    # name, constraint, conclusion
    ("GOrd.peel", k_free, C_peel),
    ("GOrd.shiftD", k_free, C_shiftD),
    ("GOrd.shift", k_free, C_shift),
    ("GOrd.weight", k_free, C_weight),
    ("GOrd.scale", k_free, C_scale),
    ("GOrd.dropFirst", k_d0, C_dropFirst),
    ("GOrd.dropLast", k_bLast, C_dropLast),
    ("GOrd.pad", k_free, C_pad),
] + [(f"GOrd.peel_iter(l={l})", k_free, C_peel_iter(l)) for l in range(0, 5)] \
  + [(f"GOrd.shift_iter(l={l})", k_free, C_shift_iter(l)) for l in range(0, 5)] + [
    ("delta_zero", k_free, C_delta),
    ("eps_zero", k_free, C_eps),
    ("beta_zero", k_free, C_beta),
    ("gamma_zero", k_free, C_gamma),
    ("pair1_{UL,UR,LL,LR}", k_free, blocks(1)),
    ("pair2_{UL,UR,LL,LR}", k_free, blocks(2)),
    ("pair3_{UL,UR,LL,LR}", k_c1, blocks(3)),
    ("case_i core (3.8 + dropFirst x2)", k_c01, C_case_i_core),
    ("case_ii core (3.7 + dropLast x2)", k_cLast2, C_case_ii_core),
]

KINDS = [k_free, k_d0, k_bLast, k_c1, k_c01, k_cLast2]

t0 = time.time()
print(f"# Method 1: span test, p <= {PMAX}, N <= 9, m, n in {{0,1,2}}")
FAILS1 = []
for p in range(0, PMAX + 1):
    nh = len(gord_words(p))
    for N in range(0, 10):
        L = N + 6
        for m in range(0, 3):
            for n in range(0, 3):
                for kind in KINDS:
                    lem = [x for x in LEMMAS if x[1] is kind]
                    S = nh + 6
                    H = []
                    cols = OrderedDict()
                    for s in range(S):
                        a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
                        c, d, b = rvec(L, rng), rvec(L, rng), rvec(L, rng)
                        kind(N, c, d, a, b)
                        R = gres(m, n, p, N, c, d, a, b)
                        H.append([R[w] for w in gord_words(p)])
                        for name, _, f in lem:
                            for key, val in f(m, n, p, N, c, d, a, b).items():
                                cols.setdefault((name, key), []).append(val)
                    bad = set(span_test(H, cols))
                    for (name, key) in cols:
                        ok = (name, key) not in bad
                        rec(name, ok, (m, n, p, N, key))
                        if not ok:
                            FAILS1.append((name, m, n, p, N, key))
                    # lemmas with no conclusion entries for these parameters count as vacuous
    print(f"  p={p} done ({time.time() - t0:.1f}s)", flush=True)

# Cat.toGen: hypothesis Cat n p s a b (ordinary tableau), conclusion GOrd 1 n p (s-1) ...
for p in range(0, PMAX + 1):
    ws = gord_words(p)
    for s in range(0, 10):
        L = s + 6
        for n in range(0, 3):
            H, cols = [], OrderedDict()
            for smp in range(len(ws) + 6):
                a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
                b = rvec(L, rng)
                H.append([(dot(s, b, wvec(a, w, L)) - fmod(lam_exact(w)) * catMom(n, len(w) + 1)) % P for w in ws])
                gc = genC(a, L)
                R = gres(1, n, p, tsub(s, 1), gc, gc, shT(1, a), shV(1, b))
                for key, val in R.items():
                    cols.setdefault(key, []).append(val)
            bad = set(span_test(H, cols))
            for key in cols:
                ok = key not in bad
                rec("Cat.toGen", ok, (n, p, s, key))
                if not ok:
                    FAILS1.append(("Cat.toGen", n, p, s, key))

# noGen_2_4: the hypothesis system GOrd m n 4 2 is inconsistent (constant 1 in the span)
for m in range(0, 4):
    for n in range(0, 4):
        H = []
        for smp in range(len(gord_words(4)) + 6):
            L = 8
            a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
            c, d, b = rvec(L, rng), rvec(L, rng), rvec(L, rng)
            R = gres(m, n, 4, 2, c, d, a, b)
            H.append([R[w] for w in gord_words(4)])
        rec("noGen_2_4 (GOrd m n 4 2 inconsistent)", not span_test(H, {"one": [1] * len(H)}), (m, n))

print(f"# Method 1 done ({time.time() - t0:.1f}s)")

# ---------- Method 2: direct test at large N ----------
print("# Method 2: direct test on constructed points of GOrd (N >= number of conditions)")
for p in range(2, min(PMAX, 7) + 1):
    nh = len(gord_words(p))
    for N in (nh + 1, nh + 3):
        L = N + 4
        for (m, n) in ((0, 0), (1, 0), (2, 1)):
            for name, kind, f in LEMMAS:
                for trial in range(2):
                    a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
                    c, d = rvec(L, rng), rvec(L, rng)
                    bfix = {}
                    dummy_b = [0] * L
                    kind(N, c, d, a, dummy_b)
                    if kind is k_bLast:
                        bfix = {tsub(N, 1): 0}
                    pt = gord_point(m, n, p, N, L, rng, c=c, d=d, a=a, bfix=bfix)
                    if pt is None:
                        rec("[direct] " + name, True, "no point")
                        continue
                    c, d, a, b = pt
                    R = f(m, n, p, N, c, d, a, b)
                    bad = [k for k, v in R.items() if v % P]
                    rec("[direct] " + name, not bad, (m, n, p, N, bad[:3]))
print(f"# Method 2 done ({time.time() - t0:.1f}s)")

w = max(len(k) for k in RES)
nf = 0
for k, (ok, bad, info) in RES.items():
    st = "PASS" if bad == 0 else "FAIL"
    nf += bad
    print(f"{k:<{w}}  {st}  pass={ok:<6} fail={bad:<5} {'' if not info else 'first failures: ' + str(info)}")
print(f"{len(RES)} rows, {nf} failures")
if FAILS1:
    print("Method-1 failures (not counterexamples by themselves):")
    for x in FAILS1[:200]:
        print("  ", x)
