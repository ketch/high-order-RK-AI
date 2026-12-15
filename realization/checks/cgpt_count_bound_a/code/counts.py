"""Check A of realization/checks/cgpt_count_bound/CLAIM.md, claims 1-3 (counts and bounds).

Usage: python3 counts.py PMAX [LO HI]
  - with LO HI: only the comparison with figures/stage_bounds.py construction(p) for LO <= p <= HI
    (that function is slow; the range is split over several processes).
  - otherwise: all other checks for p = 3..PMAX (and m, n up to PMAX).

Everything is exact integer arithmetic. Three independent ways of counting:
  sim_*   : layer-by-layer simulation of steps 3-5 of realization/nonlinear/PROOF.md (written here from the text):
            fronts f_n, the stages of every layer, free stages, pool, endpoint.
  claim_* : the nonrecursive formula of CLAIM.md (n_j, J, h, F closed form m r_m - binom(r_m+1,3), U, C_j).
  construction(p) of figures/stage_bounds.py, extracted from the file with ast (no import of matplotlib).
"""
import ast
import sys
import time
from math import comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]


def T(m):
    return m * (m + 1) // 2


def r_of(i):
    """least r >= 0 with T(r) >= i, by integer square root (checked against a loop below)"""
    if i <= 0:
        return 0
    r = (isqrt(8 * i + 1) - 1) // 2      # largest r with T(r) <= i
    return r if T(r) >= i else r + 1


def is_tri(f):
    r = (isqrt(8 * f + 1) - 1) // 2
    return T(r) == f


# ---------------------------------------------------------------- layer simulation (PROOF.md steps 3-5)
def sim_pipeline(q, K, mode):
    """Stages added by step 3 from the front q to K: layers plus free stages.
    mode 'written': a free stage at every new front f (q < f <= K).
    mode 'tri': a free stage only at fronts f that are triangular numbers with q < f < K.
    Returns (layer stages, free stages)."""
    assert 0 <= q < K
    rK = r_of(K)
    hp = K + rK - 1
    # f_n = max(q, #{i >= 1 : i + r_i - 1 <= n}); i + r_i is strictly increasing, so keep a pointer
    ptr = 0                                  # number of i with i + r_i - 1 <= n
    f_prev = q
    layer_stages = 0
    free = 0
    for n in range(q + 1, hp + 1):
        while ptr + 1 + r_of(ptr + 1) - 1 <= n:
            ptr += 1
        fn = max(q, ptr)
        layer_stages += n - f_prev           # stages i = f_{n-1}+1 .. n
        if fn > f_prev:
            assert fn == f_prev + 1
            if mode == 'written' or (mode == 'tri' and q < fn < K and is_tri(fn)):
                free += 1
        f_prev = fn
    assert f_prev == K
    return layer_stages, free


_D = {}


def sim_D(n, mode):
    """Stages for dense order n: D(1) = 1, D(2) = 2, step 4 with K' = n-1, q = floor((n-1)/2)."""
    key = (n, mode)
    if key in _D:
        return _D[key]
    if n <= 2:
        v = n
    else:
        K, q = n - 1, (n - 1) // 2
        assert q >= 1 and q < K <= 2 * q + 1
        ls, fr = sim_pipeline(q, K, mode)
        v = sim_D(q, mode) + (q + 1) + ls + fr
    _D[key] = v
    return v


def sim_a(p, mode):
    """Step 5: n = floor((p-1)/2), e = p-n-2; D(n) + n + n2, n2 = 1 + Delta(0,e) + e (second system as written)."""
    n = (p - 1) // 2
    e = p - n - 2
    assert 0 <= e <= n and n >= 1
    return sim_D(n, mode) + n + sim_n2(e)


_N2 = {}


def sim_n2(e):
    """stages of the second system of step 5: stage 1 plus step 3 (linear sense) from q = 0 to e, as written"""
    if e not in _N2:
        n2 = 1
        if e > 0:
            ls, fr = sim_pipeline(0, e, 'written')
            assert fr == e
            n2 += ls + fr
        _N2[e] = n2
    return _N2[e]


# ---------------------------------------------------------------- CLAIM.md formula
def F_closed(m):
    if m <= 0:
        return 0
    R = r_of(m)
    return m * R - comb(R + 1, 3)


def U(m):
    return 0 if m <= 0 else T(r_of(m) - 1)


def h(m):
    return (isqrt(8 * m + 1) - 1) // 2


def claim_a(p, mode):
    n = (p - 1) // 2
    e = p - n - 2
    J = (n + 1).bit_length() - 1 - 1        # floor(log2(n+1)) - 1
    nj = [(n + 1) // 2 ** j - 1 for j in range(J + 1)]
    assert nj[0] == n and nj[J] in (1, 2)
    tot = nj[J] + n + 1 + F_closed(e) + U(e) + e
    for j in range(J):
        C = (nj[j] - 1 - nj[j + 1]) if mode == 'written' else (h(nj[j] - 2) - h(nj[j + 1]))
        tot += nj[j + 1] + 1 + F_closed(nj[j] - 1) - F_closed(nj[j + 1]) + U(nj[j] - 1) + C
    return tot


# ---------------------------------------------------------------- figures/stage_bounds.py construction(p)
def load_construction():
    src = (ROOT / "figures" / "stage_bounds.py").read_text()
    tree = ast.parse(src)
    fn = [x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name == "construction"]
    assert len(fn) == 1
    ns = {}
    exec(compile(ast.Module(body=fn, type_ignores=[]), "stage_bounds.py:construction", "exec"), ns)
    return ns["construction"]


def le_bound(cnt, p, lin2):
    """cnt <= (2/3) p^{3/2} + (lin2/2) p, exactly: 6 cnt - 3 lin2 p <= 4 p^{3/2}."""
    L = 6 * cnt - 3 * lin2 * p
    return L <= 0 or L * L <= 16 * p ** 3


def main_bounds(PMAX):
    t0 = time.time()
    # r_i by a loop, for the closed form used above
    rr = 0
    for i in range(0, 5 * PMAX):
        while T(rr) < i:
            rr += 1
        assert r_of(i) == rr
    # F(m) = sum r_i = m r_m - binom(r_m+1,3) = max_j (j m - (j^3-j)/6); 243 F^2 <= (6m+1)^3
    Fs = 0
    for m in range(0, PMAX + 1):
        if m > 0:
            Fs += r_of(m)
        assert F_closed(m) == Fs
        R = r_of(m)
        vals = [6 * j * m - (j ** 3 - j) for j in range(0, R + 3)]   # 6 g(j)
        assert 6 * Fs == max(vals)
        # beyond R+2 the differences m - T(j) are negative, so the max is attained by j <= R+1
        assert 243 * Fs * Fs <= (6 * m + 1) ** 3
        # U(m) <= m-1 for m >= 1; h counts triangular numbers T(r) <= m, r >= 1
        if m >= 1:
            assert U(m) <= m - 1
            assert h(m) == sum(1 for r in range(1, m + 2) if T(r) <= m) if m < 3000 else True
    print("F identities, max form and F(m) <= (2 sqrt2/3)(m+1/6)^{3/2}: m = 0..%d hold [X]" % PMAX, flush=True)
    # E(n) = D(n) - F(n) <= 4n (written), <= 3n (tri); the sharper forms derived in CHECK.md
    worst = {}
    for mode, c, sharp in (('written', 4, lambda n: 4 * n - 4 - r_of(n)), ('tri', 3, lambda n: 3 * n - 3)):
        wmax = None
        for n in range(1, PMAX + 1):
            E = sim_D(n, mode) - F_closed(n)
            assert E <= c * n, (mode, n, E)
            if n >= 3:
                assert E <= sharp(n), (mode, n, E)
            ratio = (E, n)
            if wmax is None or E * wmax[1] > wmax[0] * n:
                wmax = ratio
        worst[mode] = wmax
    print("E(n) <= 4n (as written; also <= 4n-4-r_n for n>=3) and E(n) <= 3n (refined; also <= 3n-3 for n>=3): "
          "n = 1..%d hold [X]; max E(n)/n: %s" % (PMAX, worst), flush=True)
    # stage counts: simulation == CLAIM formula; bounds of claims 1 and 2; also the old 4p bound
    slack = {'written': None, 'tri': None}
    for p in range(3, PMAX + 1):
        for mode, lin2 in (('written', 7), ('tri', 6)):
            s = sim_a(p, mode)
            assert s == claim_a(p, mode), (p, mode, s, claim_a(p, mode))
            assert le_bound(s, p, lin2), (p, mode, s)
            if mode == 'written':
                assert le_bound(s, p, 8)
            # does a smaller linear coefficient (lin2-1)/2 fail somewhere? record the largest (s - (2/3)p^1.5)/p
            x = (s - 2 / 3 * p ** 1.5) / p
            if slack[mode] is None or x > slack[mode][0]:
                slack[mode] = (x, p)
        assert sim_a(p, 'tri') <= sim_a(p, 'written')
    print("sim == CLAIM formula, as written <= floor((2/3)p^{3/2} + (7/2)p), refined <= floor((2/3)p^{3/2} + 3p): "
          "p = 3..%d hold [X]" % PMAX, flush=True)
    print("largest (count - (2/3)p^{3/2})/p [N, float]: as written %.6f at p = %d; refined %.6f at p = %d"
          % (slack['written'][0], slack['written'][1], slack['tri'][0], slack['tri'][1]), flush=True)
    for p in (3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 20, 50, 60, 100, 1000):
        if p <= PMAX:
            print("p %5d  as written %6d  refined %6d" % (p, sim_a(p, 'written'), sim_a(p, 'tri')), flush=True)
    print("%.1fs" % (time.time() - t0))


def main_construction(lo, hi):
    t0 = time.time()
    construction = load_construction()
    for p in range(lo, hi + 1):
        assert construction(p) == sim_a(p, 'written') == claim_a(p, 'written'), p
    print("construction(p) of figures/stage_bounds.py == simulated count (as written) == CLAIM formula: "
          "p = %d..%d [X] %.1fs" % (lo, hi, time.time() - t0), flush=True)


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    if len(sys.argv) == 4:
        main_construction(int(sys.argv[2]), int(sys.argv[3]))
    else:
        main_bounds(int(sys.argv[1]))
