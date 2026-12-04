"""Index arithmetic of Butcher (1975), Secs. 4-5 (blueprint Secs. 5, 7). Butcher's stage count s.

- u_n (u_0 = 5, u_{n+1} = floor((4u_n+2n+3)/3)) and the printed values u_0..u_9.
- u_n >= 2n+5 (gives Lemma 5.1 for every p >= u_n).
- Lemma 5.1, 5.2 for all p >= u_n (not only p = u_n), n <= 40, p <= u_n + 300.
- Lemma 5.2 in the 'omega form' (for every U, not only U = u_n), to see which hypotheses Lean's
  omega needs.
- Side conditions used in the proof of Theorem 4.3, for every (p,s) with p+2 <= 2s <= 3p-5,
  p <= 600: q = floor((p-1)/2), r = floor((s-q)/2):
    r >= 1; q+r+2 <= p (blocks other than the lower-right one use words of length <= q+r);
    the lower-right block may contain entries with words of length 2r+1 > p-2 (order p+1):
    this happens exactly when p is even and 2s = 3p-6; such entries lie in at most e = 1 row,
    and the rank count q + e < 2(q+r) - (s-2) still holds; r <= s-3 except at (p,s) = (4,3).
- Base case: for s = p >= 5, Theorem 4.3's smaller scheme (s-1-r, p-r) has the form (S, S+1),
  S >= 3.
"""


def u(n):
    v = 5
    for k in range(n):
        v = (4 * v + 2 * k + 3) // 3
    return v


def main():
    us = [u(n) for n in range(10)]
    print("u_0..u_9 =", us)
    assert us == [5, 7, 11, 17, 25, 37, 53, 75, 105, 146]
    assert us[:4] == [5, 7, 11, 17]
    for n in range(0, 200):
        assert u(n) >= 2 * n + 5
        assert u(n + 1) > u(n)
    print("u_n >= 2n+5 and u_{n+1} > u_n for n < 200: OK")
    for n in range(0, 41):
        for p in range(u(n), u(n) + 301):
            s = p + n
            assert p + 2 <= 2 * s <= 3 * p - 5, ("5.1", n, p)
            s = p + n + 1
            if p >= u(n + 1):
                q = (p - 1) // 2
                r = (s - q) // 2
                assert p - r >= u(n), ("5.2", n, p)
                assert s - 1 - r == (p - r) + n
    print("Lemma 5.1 and 5.2 for all p in [u_n, u_n+300], n <= 40: OK")
    # omega form of Lemma 5.2: for which U does (4U+2n+3)//3 <= p imply U <= p - r ?
    fails = []
    for n in range(0, 30):
        for U in range(0, 200):
            for p in range((4 * U + 2 * n + 3) // 3, (4 * U + 2 * n + 3) // 3 + 60):
                s = p + n + 1
                q = (p - 1) // 2
                r = (s - q) // 2
                if not (U <= p - r):
                    fails.append((n, U, p))
    minU_fail = max((f[1] for f in fails), default=None)
    print("Lemma 5.2 with arbitrary U in place of u_n: %d failures; largest failing U = %s"
          % (len(fails), minU_fail))
    bad_with_hyp = [f for f in fails if f[1] >= 2 * f[0] + 5]
    print("  failures with U >= 2n+5:", len(bad_with_hyp))
    assert not bad_with_hyp
    # Theorem 4.3 side conditions
    cnt = 0
    over = []
    for p in range(1, 601):
        for s in range(1, 2 * p):
            if not (p + 2 <= 2 * s <= 3 * p - 5):
                continue
            cnt += 1
            q = (p - 1) // 2
            r = (s - q) // 2
            assert r >= 1, (p, s)
            assert q + r + 2 <= p and 2 * q + 1 <= p, (p, s)
            # lower-right block entries (i',j' < r) use words of length 3+i'+j'; those with
            # 3+i'+j' > p-2 are not fixed by the conditions. They lie in rows i' >= p-4-(r-1),
            # so the lower-right block has rank <= e = max(0, 2r+3-p).
            e = max(0, 2 * r + 3 - p)
            if e > 0:
                over.append((p, s, q, r, e))
            # Sylvester: if U, V both had rank q+r, rank(UV) >= 2(q+r)-(s-2); need > q+e
            assert q + e < 2 * (q + r) - (s - 2), (p, s)
            assert e <= 1, (p, s)
            assert r <= s - 3 or (p, s) == (4, 3), (p, s)
    print("Theorem 4.3 side conditions for all %d pairs (p,s), p <= 600: OK" % cnt)
    print("pairs where some lower-right entry needs a tree of order p+1 (Butcher's claim fails):",
          len(over), "pairs, all with e = 1; first ones (p,s,q,r,e):", over[:5])
    assert all(p % 2 == 0 and 2 * s == 3 * p - 6 for (p, s, q, r, e) in over)
    print("  they are exactly p even, 2s = 3p-6; the rank count still works (q+e < 2(q+r)-(s-2))")
    for p in range(5, 2000):
        s = p
        q = (p - 1) // 2
        r = (s - q) // 2
        S = s - 1 - r
        assert p - r == S + 1 and S >= 3, p
    print("base case: for s = p in [5, 2000), (s-1-r, p-r) = (S, S+1) with S >= 3: OK")
    # which pairs (s,p) = (p+n, p) does the induction reach
    print("(s,p) at the induction boundary p = u_n, s = p+n, with r and the smaller pair (s-1-r, p-r):")
    for n in range(0, 8):
        p = u(n); s = p + n; q = (p - 1) // 2; r = (s - q) // 2
        print("   n=%d: (s,p)=(%d,%d), q=%d, r=%d, smaller (%d,%d)" % (n, s, p, q, r, s - 1 - r, p - r))


if __name__ == '__main__':
    main()
