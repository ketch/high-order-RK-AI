"""Check B of realization/checks/cgpt_count_bound/CLAIM.md, claims 1-3: stage counts and bounds, exact integer arithmetic.

Own code. Does not import cgpt/ code. Reads construction(p) from figures/stage_bounds.py by extracting the function
source with ast (the module itself is not imported, since it reads README.md and plots at import time).

usage: python3 counts.py PMAX MMAX
  PMAX: check orders p = 3..PMAX; MMAX: check the identities for F(m) for m = 0..MMAX.

Notation (as in realization/nonlinear/PROOF.md): T(j) = j(j+1)/2; r_m = least j >= 0 with T(j) >= m;
F(m) = sum_{i=1}^m r_i; U(m) = T(r_m - 1) for m >= 1, U(0) = 0; Delta(q,K) = F(K) - F(q) + U(K) for K > q.
D_w(n), D_r(n): stage counts of step 4 as written (K'-q free stages) and refined (free stage only at triangular
fronts f with q < f < K'), D(1) = 1, D(2) = 2, q = floor((n-1)/2), K' = n-1.
"""
import ast
import sys
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]


def T(j):
    return j * (j + 1) // 2


def r_slow(m):
    j = 0
    while T(j) < m:
        j += 1
    return j


def r(m):
    j = (isqrt(8 * m + 1) - 1) // 2      # largest j with T(j) <= m
    return j if T(j) >= m else j + 1


def F_closed(m):
    R = r(m)
    return m * R - comb(R + 1, 3)


def U(m):
    return 0 if m == 0 else T(r(m) - 1)


def hfun(m):
    """largest j with T(j) <= m (ChatGPT's h)"""
    return (isqrt(8 * m + 1) - 1) // 2


# ---- step-by-step counts of PROOF.md, written from the text of steps 3-5 (not from the closed forms) ----------------
def front_seq(q, K):
    """f_n for n = q..h' of step 3, and h'"""
    rr = {i: r_slow(i) if K <= 3000 else r(i) for i in range(1, K + 1)}
    hp = K + rr[K] - 1
    f = {q: q}
    cnt = 0                                          # #{1 <= i <= K: i + r_i - 1 <= n}; i + r_i increases strictly
    for n in range(q + 1, hp + 1):
        while cnt < K and cnt + 1 + rr[cnt + 1] - 1 <= n:
            cnt += 1
        f[n] = max(q, cnt)
    if K <= 60:                                      # the definition, literally, as a control of the pointer
        for n in range(q + 1, hp + 1):
            assert f[n] == max(q, sum(1 for i in range(1, K + 1) if i + rr[i] - 1 <= n))
    return f, hp


def pipeline_count(q, K, variant):
    """stages added by step 3 (layers plus free stages), counted layer by layer"""
    if K == q:
        return 0
    f, hp = front_seq(q, K)
    assert f[hp] == K
    stages = 0
    free = 0
    for n in range(q + 1, hp + 1):
        assert f[n] <= f[n - 1] + 1
        stages += n - f[n - 1]                      # stages i = f_{n-1}+1..n of layer n
        if f[n] == f[n - 1] + 1:                    # the front advances to f = f[n]
            fr = f[n]
            if variant == "written":
                free += 1
            elif variant == "refined":
                if q < fr < K and T(r_slow(fr)) == fr:
                    free += 1
            elif variant == "none":
                pass
            else:
                raise ValueError(variant)
    return stages + free


@lru_cache(None)
def D_step(n, variant):
    if n <= 2:
        return n
    q, K = (n - 1) // 2, n - 1
    assert 1 <= q < K <= 2 * q + 1
    return D_step(q, variant) + (q + 1) + pipeline_count(q, K, variant)


def total_step(p, variant):
    n = (p - 1) // 2
    e = p - n - 2
    assert 0 <= e <= n and n >= 1
    return D_step(n, variant) + n + 1 + pipeline_count(0, e, "written")   # step 5 keeps its e free stages


# ---- the same counts from the closed forms (faster; compared with the step counts) --------------------------------
@lru_cache(None)
def D_rec(n, variant):
    if n <= 2:
        return n
    q, K = (n - 1) // 2, n - 1
    C = K - q if variant == "written" else sum(1 for j in range(1, K + 1) if q < T(j) < K)
    return D_rec(q, variant) + q + 1 + F_closed(K) - F_closed(q) + U(K) + C


def total_rec(p, variant):
    n = (p - 1) // 2
    e = p - n - 2
    return D_rec(n, variant) + n + 1 + F_closed(e) + U(e) + e


# ---- ChatGPT's nonrecursive formula, implemented as stated in CLAIM.md ---------------------------------------------
def total_cgpt(p, variant):
    n = (p - 1) // 2
    e = p - n - 2
    J = (n + 1).bit_length() - 1 - 1           # floor(log2(n+1)) - 1
    nj = [(n + 1) // 2 ** j - 1 for j in range(J + 1)]
    assert nj[0] == n and nj[J] in (1, 2)
    s = nj[J] + n + 1 + F_closed(e) + U(e) + e
    for j in range(J):
        C = nj[j] - 1 - nj[j + 1] if variant == "written" else hfun(nj[j] - 2) - hfun(nj[j + 1])
        s += nj[j + 1] + 1 + F_closed(nj[j] - 1) - F_closed(nj[j + 1]) + U(nj[j] - 1) + C
    return s


def load_construction():
    src = (ROOT / "figures" / "stage_bounds.py").read_text()
    tree = ast.parse(src)
    fn = [x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name == "construction"]
    assert len(fn) == 1
    ns = {}
    exec(compile(ast.Module(body=fn, type_ignores=[]), "stage_bounds_construction", "exec"), ns)
    return ns["construction"]


def le_bound(count, p, lin6):
    """exact test of count <= (2/3) p^{3/2} + (lin6/6) p, i.e. 6 count - lin6 p <= 4 p^{3/2}"""
    L = 6 * count - lin6 * p
    return L <= 0 or L * L <= 16 * p ** 3


def main():
    PMAX, MMAX = int(sys.argv[1]), int(sys.argv[2])
    construction = load_construction()
    fails = []

    # claim 3: identities for F
    Fsum = 0
    for m in range(0, MMAX + 1):
        if m >= 1:
            Fsum += r(m)
        if m <= 3000:
            assert r(m) == r_slow(m)
        R = r(m)
        assert Fsum == F_closed(m), m
        g = lambda j: j * m - (j ** 3 - j) // 6        # (j^3-j)/6 is an integer
        gmax = max(g(j) for j in (range(0, R + 3) if m <= 20000 else range(max(R - 2, 0), R + 3)))
        assert gmax == Fsum and g(R) == Fsum, m
        if R >= 1:
            assert g(R) > g(R - 1) or m == 0
        assert g(R + 1) <= g(R) and g(R + 2) < g(R + 1)    # decreasing after r_m (g(j+1)-g(j) = m - T(j))
        assert 243 * Fsum * Fsum <= (6 * m + 1) ** 3, m     # F(m) <= (2 sqrt2/3)(m+1/6)^{3/2}
        assert U(m) <= max(m - 1, 0)
    print("F identities (max over all j >= 0 for m <= 20000, over r_m-2..r_m+2 above) and F(m) <= (2sqrt2/3)(m+1/6)^{3/2}: hold for m = 0..%d [X]" % MMAX, flush=True)

    # recursion facts for E(n) = D(n) - F(n)
    NMAX = (PMAX - 1) // 2
    worstE = {"written": (-10 ** 9, None), "refined": (-10 ** 9, None)}
    for n in range(1, NMAX + 1):
        for v, lim in (("written", 4), ("refined", 3)):
            E = D_rec(n, v) - F_closed(n)
            assert E <= lim * n, (v, n, E)
            if n >= 3:
                q, K = (n - 1) // 2, n - 1
                C = sum(1 for j in range(1, K + 1) if q < T(j) < K)
                assert C <= r(n) - 1
            if E - lim * n > worstE[v][0]:
                worstE[v] = (E - lim * n, n)
    print("E_w(n) <= 4n and E_r(n) <= 3n for n = 1..%d [X]; max of E-4n, E-3n:" % NMAX, worstE, flush=True)

    # step counts vs closed forms vs ChatGPT formula vs construction(p)
    STEP_MAX = min(PMAX, 2000)
    for p in range(3, PMAX + 1):
        tw, tr = total_rec(p, "written"), total_rec(p, "refined")
        if p <= STEP_MAX:
            assert total_step(p, "written") == tw, p
            assert total_step(p, "refined") == tr, p
        assert total_cgpt(p, "written") == tw, p
        assert total_cgpt(p, "refined") == tr, p
        if p <= STEP_MAX:
            assert construction(p) == tw, p        # larger p: construction_cmp.py (construction(p) is slow there)
        if not le_bound(tw, p, 21):
            fails.append(("written 7/2", p, tw))
        if not le_bound(tr, p, 18):
            fails.append(("refined 3", p, tr))
        # the endpoint inequalities of the claimed proof
        n = (p - 1) // 2
        e = p - n - 2
        assert 6 * n + 1 <= 3 * p and 6 * e + 1 <= 3 * p      # n+1/6, e+1/6 <= p/2
        assert 2 * (5 * n + 2 * e) <= 7 * p and 4 * n + 2 * e <= 3 * p
    print("step counts == closed forms == construction(p) for p = 3..%d; closed forms == CLAIM.md formula for "
          "p = 3..%d [X]" % (STEP_MAX, PMAX), flush=True)
    print("bound failures:", fails[:20], "number:", len(fails))

    # tightness: least slack of the bounds, in units of p
    for v, lin6 in (("written", 21), ("refined", 18)):
        best = None
        for p in range(3, PMAX + 1):
            c = total_rec(p, v)
            slack = (2 / 3) * p ** 1.5 + lin6 / 6 * p - c
            if best is None or slack / p < best[0]:
                best = (slack / p, p, c)
        print("least slack/p (%s): %.4f at p = %d (count %d) [N]" % (v, *best))

    print("table (p: written / refined):")
    for p, a, b in ((20, 90, 85), (50, 348, 333), (60, 449, 429), (100, 932, 896), (1000, 24347, 23886)):
        tw, tr = total_rec(p, "written"), total_rec(p, "refined")
        print("  %5d: %6d / %6d   CLAIM: %6d / %6d   %s" % (p, tw, tr, a, b, "agree" if (tw, tr) == (a, b) else "DIFFER"))
    print("small p (written, refined, dense-only 'none' variant with endpoint free stages):")
    print("  ", [(p, total_rec(p, "written"), total_rec(p, "refined"), total_step(p, "none")) for p in range(3, 31)])
    print("refined dense + endpoint without its e free stages, p = 100, 1000 (the cgpt note's 847, 23387):",
          [total_rec(p, "refined") - (p - (p - 1) // 2 - 2) for p in (100, 1000)])


if __name__ == "__main__":
    main()
