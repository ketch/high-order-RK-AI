"""count_patterns.py: checker A's test of the counting claim of NOTES Sections 1 and 3.

Sign patterns of b on the stages 2..n (distinct nodes in the open interval (0,1), so Q >= 0 on [0,1] is >= 0 at every
node and vanishes only at double roots, at most floor(m/2) nodes), with the forced dimensions d_k. For each k with
2k+1 <= p (k >= 3), m = p-1-2k:
  Cor 3: g_m (fewest sign errors against a sign sequence with <= m changes) >= d_k (r_k <= d_k);
  Cor 2: every vector of a d_k-dimensional F_k in general position vanishes at <= d_k - 1 stages; the fewest sign
         changes of b on what remains must be >= m+1;
  Cor 4: with Q vanishing at up to floor(m/2) stages of one sign (worst case) and r = d_k: n+ >= k+1+d_k, n- >= d_k.
"""


def gm(sg, m):
    best = {(0, sg[0]): 0, (0, -sg[0]): 1}
    for s in sg[1:]:
        nb = {}
        for (j, t), cost in best.items():
            for t2 in (1, -1):
                j2 = j + (t2 != t)
                if j2 <= m: nb[(j2, t2)] = min(nb.get((j2, t2), 99), cost + (s != t2))
        best = nb
    return min(best.values())


def min_changes_after_removal(sg, rem):
    # fewest sign changes of a subsequence of length len(sg) - rem (DP over kept elements: state = last kept sign)
    n = len(sg); keep = n - rem; INF = 99
    # dp[j][s] = min changes with j kept so far, last kept sign s
    dp = {(0, 0): 0}
    for x in sg:
        nd = dict(dp)
        for (j, s), v in dp.items():
            if j < keep:
                w = v + (1 if s != 0 and s != x else 0)
                if nd.get((j + 1, x), INF) > w: nd[(j + 1, x)] = w
        dp = nd
    return min(v for (j, s), v in dp.items() if j == keep)


def test(label, p, sg, dims):
    npos, nneg = sg.count(1), sg.count(-1)
    V = sum(1 for x, y in zip(sg, sg[1:]) if x != y)
    print('%s: p=%d, %d stages (2..n), %d positive, %d negative, %d sign changes' % (label, p, len(sg), npos, nneg, V))
    allok = True
    for k, d in dims.items():
        m = p - 1 - 2 * k
        if m < 0: continue
        g = gm(sg, m); c2 = min_changes_after_removal(sg, d - 1); kill = m // 2
        ok3 = g >= d; ok2 = c2 >= m + 1; ok4 = (npos - kill >= k + 1 + d) and (nneg - kill >= d)
        ok4_noq = (npos >= k + 1 + d) and (nneg >= d)
        allok &= ok2 and ok3 and ok4
        print('  k=%d m=%d d_k=%d: Cor3 g_m=%d %s; Cor2 min changes after removing %d = %d (need %d) %s; Cor4 (Q without zeros) %s, (Q with %d zeros, worst case) %s' % (
            k, m, d, g, 'ok' if ok3 else 'FAILS', d - 1, c2, m + 1, 'ok' if ok2 else 'FAILS', 'ok' if ok4_noq else 'FAILS', kill, 'ok' if ok4 else 'FAILS'))
    print('  all hold:', allok)


d16 = {3: 1, 4: 2, 5: 3, 6: 5, 7: 7}
d16b = {3: 1, 4: 2, 5: 3, 6: 6, 7: 7}
d17 = {3: 1, 4: 2, 5: 3, 6: 5, 7: 7, 8: 9}
d17b = {3: 1, 4: 2, 5: 3, 6: 6, 7: 7, 8: 9}
alt24 = [1 if i % 2 == 0 else -1 for i in range(24)]
p15n9 = [1, -1] * 9 + [1] * 6
alt27 = [1 if i % 2 == 0 else -1 for i in range(27)]
p18n9 = [1, -1] * 9 + [1] * 9
test('(16,25) fully alternating 12/12', 16, alt24, d16)
test('(16,25) 15/9, 18 changes', 16, p15n9, d16)
test('(16,25) 15/9, 18 changes, d_6 = 6', 16, p15n9, d16b)
test('(17,28) fully alternating 14/13', 17, alt27, d17)
test('(17,28) 18/9, 18 changes', 17, p18n9, d17)
test('(17,28) 18/9, 18 changes, d_6 = 6', 17, p18n9, d17b)
# brute-force check of gm on short random sequences against enumeration of all sign sequences with <= m changes
import random, itertools
random.seed(1)
for _ in range(300):
    L = random.randint(1, 10); s = [random.choice((1, -1)) for _ in range(L)]; m = random.randint(0, 4)
    best = min(sum(a != b for a, b in zip(s, t)) for t in itertools.product((1, -1), repeat=L)
               if sum(1 for x, y in zip(t, t[1:]) if x != y) <= m)
    assert best == gm(s, m), (s, m)
    rem = random.randint(0, L - 1)
    bc = min(sum(1 for x, y in zip(sub, sub[1:]) if x != y) for sub in itertools.combinations(s, L - rem))
    assert bc == min_changes_after_removal(s, rem), (s, rem)
print('DP checks against brute force: 300 random cases agree')
