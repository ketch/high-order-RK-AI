"""Control for mysched.width: random small DAGs, W(D) compared with exhaustive enumeration of all schedules."""
import random, itertools, mysched
def brute(P, D):
    n = len(P); best = None
    lev = mysched.levels(P)
    def rec(i, step):
        nonlocal best
        if i == n:
            cnt = [0] * D
            for x in step: cnt[x] += 1
            w = max(cnt[1:]) if n > 1 else 1
            best = w if best is None else min(best, w); return
        lo = max([step[j] + 1 for j in P[i]] + [1])
        for t in range(lo, D): rec(i + 1, step + [t])
    rec(1, [0]); return best
rnd = random.Random(5); stats = {'eq': 0, 'milp_used': 0}
for trial in range(300):
    n = rnd.randrange(4, 10)
    P = [[]] + [sorted(set([0] + [j for j in range(1, i) if rnd.random() < 0.3])) for i in range(1, n)]
    d = max(mysched.levels(P)) + 1
    D = d + rnd.randrange(0, 3)
    w, st = mysched.width(P, D)
    b = brute(P, D)
    assert w == b, (P, D, w, b)
    stats['eq'] += 1
print('all equal:', stats)
# cases where the window bound is below the true width (the milp path is exercised)
import itertools
rnd = random.Random(7); k = 0; tot = 0
while tot < 400:
    n = rnd.randrange(5, 11)
    P = [[]] + [sorted(set([0] + [j for j in range(1, i) if rnd.random() < 0.35])) for i in range(1, n)]
    d = max(mysched.levels(P)) + 1; D = d + rnd.randrange(0, 3)
    tl = mysched.tails(P); LS = [D - 1 - x for x in tl]
    LB = mysched.lower_bound(mysched.levels(P), LS, D)
    b = brute(P, D); tot += 1
    if b > LB or mysched.greedy(P, mysched.levels(P), LS, D, b) is None:
        w, st = mysched.width(P, D); assert w == b, (P, D, w, b); k += 1
print('cases needing more than bound+greedy:', k, 'of', tot, '(all equal to brute force)')
