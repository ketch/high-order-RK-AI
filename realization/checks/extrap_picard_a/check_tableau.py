"""Independent exact check of a stored odd-step GBS tableau (check A of extrap_picard, 2026-12-11).

Usage: python3 check_tableau.py FILE R [--fraction]
  FILE: tableau in the layout 'a i j value' / 'b i value' (1-based), header lines with '#'.
  R:    the construction parameter, p = 2R-1, step numbers n = 1, 3, ..., 2R-1.

Checks:
 1. Rebuild the tableau from the construction (own code): chains of explicit midpoint steps with
    Euler start, step 1/n, extrapolation weights w_n from the Vandermonde system
    sum_n w_n = 1, sum_n w_n n^(-2j) = 0 (j = 1..R-1), solved exactly (not the product formula);
    compare with the file entry by entry, after matching the stage order of the file.
 2. Order conditions b . Psi(t) = 1/gamma(t) for every rooted tree with |t| <= p, exactly
    (integer arithmetic after scaling A by L = lcm of denominators; with --fraction also in
    plain Fraction arithmetic). Count the failing trees of order p+1.
 3. Depth (1 + largest level), level sizes, stage count (p^2+3)/4.
 4. Schedule: verify the schedule printed in the file header (if present), and build an own
    McNaughton wrap-around schedule on ceil(R/2) processors and verify it.
"""
import sys
from fractions import Fraction
from math import lcm, prod, ceil
import rtrees as R


def read_tableau(fn):
    A, b, header = {}, {}, []
    s = 0
    for line in open(fn):
        line = line.strip()
        if not line:
            continue
        if line.startswith("#"):
            header.append(line)
            continue
        parts = line.split()
        if parts[0] == "a":
            i, j = int(parts[1]), int(parts[2])
            A[(i, j)] = Fraction(parts[3])
            s = max(s, i, j)
        elif parts[0] == "b":
            i = int(parts[1])
            b[i] = Fraction(parts[2])
            s = max(s, i)
        else:
            raise ValueError("unexpected line: " + line)
    return s, A, b, header


def build_own(Rr):
    """Own construction. Returns s, A (dict, 1-based), b (dict), and stage labels."""
    ns = [2 * k + 1 for k in range(Rr)]
    # extrapolation weights: solve V w = e1, V[j][n] = n^(-2j)
    m = len(ns)
    M = [[Fraction(1, n ** (2 * j)) for n in ns] + [Fraction(1 if j == 0 else 0)] for j in range(m)]
    for c in range(m):
        piv = next(r for r in range(c, m) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for r in range(m):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    w = {n: M[k][m] for k, n in enumerate(ns)}
    labels = [("root", 0, 0)]
    A, b = {}, {}
    b[1] = Fraction(0)
    for n in ns:
        H = Fraction(1, n)
        # chain stages y_1..y_(n-1); represent each y_k as a combination of f-values:
        # coef[k] = dict stage_index -> coefficient (y_k = y0 + sum coef f(stage))
        idx = {0: 1}  # y_0 is stage 1
        coef = {0: {}}
        coef[1] = {1: H}                     # Euler start
        for k in range(1, n):
            # new stage holding y_k; then y_(k+1) = y_(k-1) + 2H f(y_k)
            labels.append(("chain", n, k))
            idx[k] = len(labels)
            for j, v in coef[k].items():
                if v != 0:
                    A[(idx[k], j)] = v
            d = dict(coef[k - 1])
            d[idx[k]] = d.get(idx[k], Fraction(0)) + 2 * H
            coef[k + 1] = d
        yn = coef[n]
        for j, v in yn.items():
            b[j] = b.get(j, Fraction(0)) + w[n] * v
    s = len(labels)
    for i in range(1, s + 1):
        b.setdefault(i, Fraction(0))
    return s, A, b, labels, w


def levels(s, A):
    lev = [0] * (s + 1)
    for i in range(1, s + 1):
        deps = [j for (ii, j), v in A.items() if ii == i and v != 0]
        assert all(j < i for j in deps), "not explicit"
        lev[i] = 1 + max(lev[j] for j in deps) if deps else 0
    return lev


def order_check_int(s, A, b, qmax):
    """Return dict q -> (number of trees, number failing) using integer arithmetic."""
    L = 1
    for v in A.values():
        L = lcm(L, v.denominator)
    Ai = {k: int(v * L) for k, v in A.items() if v != 0}
    assert all(Fraction(Ai[k], L) == A[k] for k in Ai)
    rows = {i: [(j, Ai[(ii, j)]) for (ii, j) in Ai if ii == i] for i in range(1, s + 1)}
    Db = 1
    for v in b.values():
        Db = lcm(Db, v.denominator)
    bi = [0] + [int(b[i] * Db) for i in range(1, s + 1)]
    R.build(qmax)
    # g[t] = L^|t| A Psi(t) (integer vector, 1-based list), Psi'(t) = L^(|t|-1) Psi(t)
    g = []
    out = {}
    for t, ch in enumerate(R.TREES):
        q = R.ORDER[t]
        if q > qmax:
            break
        psi = [0] + [prod(g[c][i] for c in ch) for i in range(1, s + 1)]
        gt = [0] + [sum(a * psi[j] for j, a in rows[i]) for i in range(1, s + 1)]
        g.append(gt)
        lhs = sum(bi[i] * psi[i] for i in range(1, s + 1)) * R.GAMMA[t]
        rhs = Db * L ** (q - 1)
        n, f = out.get(q, (0, 0))
        out[q] = (n + 1, f + (lhs != rhs))
    return out


def order_check_fraction(s, A, b, qmax):
    R.build(qmax)
    rows = {i: [(j, A[(ii, j)]) for (ii, j) in A if ii == i and A[(ii, j)] != 0] for i in range(1, s + 1)}
    g = []
    out = {}
    for t, ch in enumerate(R.TREES):
        q = R.ORDER[t]
        if q > qmax:
            break
        psi = [None] + [prod((g[c][i] for c in ch), start=Fraction(1)) for i in range(1, s + 1)]
        g.append([None] + [sum((a * psi[j] for j, a in rows[i]), Fraction(0)) for i in range(1, s + 1)])
        val = sum((b[i] * psi[i] for i in range(1, s + 1)), Fraction(0))
        n, f = out.get(q, (0, 0))
        out[q] = (n + 1, f + (val != Fraction(1, R.GAMMA[t])))
    return out


def check_schedule(s, A, steps, D, P):
    assert steps[1] == 0
    for i in range(2, s + 1):
        assert 1 <= steps[i] <= D - 1, (i, steps[i])
    for (i, j), v in A.items():
        if v != 0:
            assert steps[i] > steps[j], (i, j, steps[i], steps[j])
    width = [sum(1 for i in range(2, s + 1) if steps[i] == k) for k in range(1, D)]
    assert max(width) <= P, width
    return width


def mcnaughton(chains, D):
    """chains: list of lists of stage indices in dependency order (each of length <= D-1).
    Wrap-around: fill processor slots 1..D-1 in turn; a chain that does not fit in the rest of a
    processor puts its LAST stages at the end of the current processor and its FIRST stages at the
    start of the next one (pieces are disjoint in time since the chain has <= D-1 stages)."""
    steps = {}
    slot = 1  # next free slot on current processor
    for ch in chains:
        Lc = len(ch)
        assert Lc <= D - 1
        room = D - 1 - slot + 1
        if Lc <= room:
            for k, st in enumerate(ch):
                steps[st] = slot + k
            slot += Lc
        else:
            tail = room                 # last `tail` stages go to slots slot..D-1 here
            head = Lc - tail            # first `head` stages go to slots 1..head next processor
            for k in range(head):
                steps[ch[k]] = 1 + k
            for k in range(tail):
                steps[ch[head + k]] = slot + k
            slot = head + 1
        if slot > D - 1:
            slot = 1
    return steps


def main(fn, Rr, use_fraction):
    p = 2 * Rr - 1
    s, A, b, header = read_tableau(fn)
    print(f"file: {fn}\nR = {Rr}, p = {p}, stages in file: {s}, (p^2+3)/4 = {(p * p + 3) // 4}")
    assert s == (p * p + 3) // 4
    s2, A2, b2, labels, w = build_own(Rr)
    assert s2 == s
    print("extrapolation weights w_n:", {n: str(v) for n, v in w.items()})
    # product formula cross-check
    for n in w:
        pf = prod((Fraction(n * n, n * n - m * m) for m in w if m != n), start=Fraction(1))
        assert pf == w[n]
    # compare with file (same stage order expected: chains n = 3, 5, ... in order)
    same = (all(A.get(k, 0) == A2.get(k, 0) for k in set(A) | set(A2))
            and all(b.get(i, 0) == b2.get(i, 0) for i in range(1, s + 1)))
    print("file tableau identical to own construction (same stage order):", same)
    assert same
    lev = levels(s, A)
    depth = 1 + max(lev[1:])
    sizes = [sum(1 for i in range(1, s + 1) if lev[i] == k) for k in range(depth)]
    print("depth:", depth, " level sizes:", sizes)
    assert depth == p
    res = order_check_int(s, A, b, p + 1)
    for q in sorted(res):
        print(f"  order {q:2d}: trees {res[q][0]:6d}, failing {res[q][1]:6d}  (integer arithmetic)")
    assert all(res[q][1] == 0 for q in res if q <= p)
    assert res[p + 1][1] > 0
    # tall tree of order p+1 fails because b A^p 1 = 0
    v = [Fraction(1)] * (s + 1)
    for _ in range(p):
        v = [Fraction(0)] + [sum((A[(i, j)] * v[j] for (ii, j) in A if ii == i), Fraction(0)) for i in range(1, s + 1)]
    print("b A^p 1 =", sum(b[i] * v[i] for i in range(1, s + 1)))
    if use_fraction:
        rf = order_check_fraction(s, A, b, p)
        print("Fraction arithmetic:", {q: rf[q] for q in sorted(rf)})
        assert all(rf[q][1] == 0 for q in rf)
    P = ceil(Rr / 2)
    for h in header:
        if "step of each stage" in h:
            st = [int(x) for x in h.split(":")[-1].split()]
            steps = [None] + st
            wdt = check_schedule(s, A, steps, p, P)
            print(f"header schedule valid in {p} steps on {P} processors, widths {wdt}")
    chains = []
    for n in [2 * k + 1 for k in range(1, Rr)]:
        chains.append([i + 1 for i, lab in enumerate(labels) if lab[0] == "chain" and lab[1] == n])
    chains.sort(key=len, reverse=True)
    st = mcnaughton(chains, p)
    steps = [None, 0] + [st[i] for i in range(2, s + 1)]
    wdt = check_schedule(s, A, steps, p, P)
    print(f"own McNaughton schedule valid in {p} steps on {P} = ceil(R/2) processors, widths {wdt}")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), "--fraction" in sys.argv)
