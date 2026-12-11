"""Relaxed game on dimension vectors u with a slack bound sigma(u_{j-2}, u_{j-1}, u_j).

A move (L, H) lowers u_j by one for L <= j <= H (cost 1 if H < k) and is allowed iff
  (V) the new u satisfies u_j >= u_{j-1} + 1 when u_{j-1} > 0, u_j >= u_{j-1}   [(F1)], and
  (G) sigma(u_{j-2}, u_{j-1}, u_j) >= 1 for every level j in [L, H] (values before the move).
sigma choices:
  'proved' : u_j - (u_{j-1} + 1) if u_{j-1} > 0 else u_j          [(F3), proved]
  'generic': max(0, u_j - 2u_{j-1} + u_{j-2}) if u_{j-1} > 0 else u_j   [equality in (F2); NOT a theorem]
  'table:FILE': largest slack observed in the samples (slack_table.py output), and 'generic' for unseen patterns
             (a conjecture [H], to be tested)
usage: python3 relaxed_slack.py kmax sigma [sigma ...]
"""
import sys
from functools import lru_cache


def make_sigma(name):
    if name == 'proved':
        return lambda a, b, c: c - b - 1 if b > 0 else c
    gen = lambda a, b, c: max(0, c - 2 * b + a) if b > 0 else c
    if name == 'generic':
        return gen
    assert name.startswith('table:')
    tab = {}
    for line in open(name[6:]):
        key = tuple(int(v) for v in line.split(')')[0].strip('(').split(','))
        ms = int(line.split('max_sp')[1].split()[0])
        tab[key] = ms
    return lambda a, b, c: max(tab.get((a, b, c), -1), gen(a, b, c))


def solve(k, sigma):
    @lru_cache(None)
    def V(u):
        if u[k] == 0:
            return 0, ()
        best = (10 ** 9, ())
        for H in range(k + 1):
            if u[H] == 0:
                continue
            for L in range(H, -1, -1):
                if u[L] == 0:
                    break
                j = L
                um2 = u[j - 2] if j >= 2 else 0
                um1 = u[j - 1] if j >= 1 else 0
                if sigma(um2, um1, u[j]) < 1:
                    break       # a lower L also needs level L: stop extending downward
                v = list(u)
                for i in range(L, H + 1):
                    v[i] -= 1
                if not all(v[i] >= v[i - 1] + (1 if v[i - 1] > 0 else 0) for i in range(1, k + 1)):
                    continue
                if not all(sigma(u[i - 2] if i >= 2 else 0, u[i - 1] if i >= 1 else 0, u[i]) >= 1 for i in range(L, H + 1)):
                    continue
                c, path = V(tuple(v))
                c += (1 if H < k else 0)
                if c < best[0]:
                    best = (c, ((L, H),) + path)
        return best
    return V(tuple(range(k + 1)))


if __name__ == '__main__':
    kmax = int(sys.argv[1])
    for name in sys.argv[2:]:
        sg = make_sigma(name)
        res = [solve(k, sg) for k in range(kmax + 1)]
        print(name, 'relaxed d_k, k = 0..%d:' % kmax, [r[0] for r in res], flush=True)
        print('   optimal moves (L,H) at k = %d:' % kmax, res[-1][1], flush=True)
