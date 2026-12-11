"""Checker A: independent re-implementation of the counts of NOTES.md Sections 3.3 (Theorem 2) and 3.6 (Theorem 3).

Part 1 (Theorem 2, 'p-1 is the limit of Lemmas 1-3').  For each branch (START, END) take the smallest dimension
vectors allowed by Lemmas 1 and 2, written in closed form (not by a recursion):
   d_0 = d_1 = 0, d_{2m+1} = m, d_{2m} = m - [START] (m >= 1);   dh_0 = 0, dh_{2m+1} = m, dh_{2m} = m - [END] (m >= 1)
(Lemma 1 for 1 <= j <= p-1 gives d_{j+2} >= d_j + 1; Lemma 2 gives d_2 >= 1 - [START], dh_2 >= 1 - [END];
 these vectors satisfy all of them with equality, so they are the pointwise minima).
Every cut k + l <= p-1 (it suffices to take k + l = p-1 since the counts increase with k, l) gives
   (I)  dim E_l + [e_n] + dh_k   if E_l has unique polynomials (2l <= p-1, or START and 2l <= p)
   (II) d_l + dim Ehat_k + [e_1] if Ehat_k has unique polynomials (2k <= p-1, or END and 2k <= p)
with e_n, e_1 as in Lemma 3(c), (d).  Bound in a branch = max over cuts; the theorem = min over branches.
Also: the hand count of the proof (Section 3.3) per case, compared with the computed one.

Part 2 (Theorem 3).  d_0 = d_1 = 0 (no START/END refinement), Lemma 1 steps j -> j+2 (j >= 1), Theorem 3 steps
j -> j+4 with the least delta such that (delta+1)(delta+6) >= j+1, allowed only if 2(j+4) <= p-1.
Bound: p = 2q+1: q+1 + d_q + dh_q;  p = 2q: q + d_{q-1} + dh_q (cut l = q-1, k = q), max with p-1.
"""
import math


def dmin(i, flag):
    if i <= 1:
        return 0
    m = i // 2
    return m if i % 2 else m - (1 if flag else 0)


def thm2(p):
    res = {}
    for S in (0, 1):
        for E in (0, 1):
            best = 0
            for l in range(p):
                k = p - 1 - l
                uE = 2 * l <= p - 1 or (S and 2 * l <= p)
                uH = 2 * k <= p - 1 or (E and 2 * k <= p)
                en = E and (2 * l <= p - 2 or (2 * l == p - 1 and S))
                e1 = S and (2 * k <= p - 2 or (2 * k == p - 1 and E))
                if uE:
                    best = max(best, l + 1 + dmin(l, S) + en + dmin(k, E))
                if uH:
                    best = max(best, dmin(l, S) + k + 1 + dmin(k, E) + e1)
            res[(S, E)] = best
    return min(res.values()), res


def delta_min(j):
    # least integer delta >= 0 with (delta+1)(delta+6) >= j+1, by the quadratic formula, then adjusted
    x = max(0, math.ceil((math.sqrt(4 * j + 29) - 7) / 2) - 1)
    while (x + 1) * (x + 6) < j + 1:
        x += 1
    return x


def dlow3(K, p):
    d = [0] * (K + 1)
    for k in range(2, K + 1):
        v = 0
        if k - 2 >= 1:
            v = max(v, d[k - 2] + 1)
        if k - 4 >= 0 and 2 * k <= p - 1:
            v = max(v, d[k - 4] + delta_min(k - 4))
        d[k] = v
    return d


def thm3(p):
    q = p // 2
    d = dlow3(q, p)
    n = (q + 1 + 2 * d[q]) if p % 2 else (q + d[q - 1] + d[q])
    return max(n, p - 1), n


if __name__ == '__main__':
    print('Part 1: Theorem 2 count, p = 3..30 (min over branches; per-branch values S,E = 00 01 10 11)')
    allok = True
    for p in range(2, 31):
        b, res = thm2(p)
        ok = (b == p - 1) if p >= 3 else True
        allok &= ok
        print(p, b, [res[(S, E)] for S in (0, 1) for E in (0, 1)], 'OK' if ok else 'DIFF')
    print('bound == p-1 for all 3 <= p <= 30:', allok)
    print()
    print('Part 2: Theorem 3 count')
    first = None
    for p in range(3, 1001):
        b, n = thm3(p)
        if n > p - 1 and first is None:
            first = p
    print('first p with Theorem-3 count > p-1:', first, ' value there:', thm3(first))
    for p in (56, 57, 58, 60, 80, 100, 101, 150, 200, 500, 1000, 10000, 100000):
        b, n = thm3(p)
        print(f'p={p}: bound {b} (raw count {n}), ratio to p^1.5 {b / p ** 1.5:.4f}')
    print('asymptotic constant 1/(3*2^1.5) =', 1 / (3 * 2 ** 1.5))
    # cross-check delta_min against the formula of the Corollary: delta >= (sqrt(4j+29)-7)/2
    for j in range(0, 2000):
        dm = delta_min(j)
        assert dm >= (math.sqrt(4 * j + 29) - 7) / 2 - 1e-12 and (dm == 0 or dm * (dm + 5) < j + 1)
    print('delta_min consistent with (sqrt(4j+29)-7)/2 for j < 2000')
