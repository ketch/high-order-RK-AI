"""Generic game ('nosp,gen' of relaxed_eps.py) plus a budget of s special moves (NOTES2.md, Section A2) -- a planning tool, not a bound.

A special move may have one more unit of slack at its top level H than the generic value u_H - 2u_(H-1) + v_(H-1) (as at stages 10
and 12 of the d_7 = 10 play); everything else as in relaxed_eps.py mode nosp,gen. Prints, for s = 0..smax, the value d_k and one
optimal pattern [(H, L, special)], in the format accepted by pattern_play.py (--pattern).
usage: python3 relaxed_budget.py k smax out.json
"""
import sys
import json
from functools import lru_cache

k, smax, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]


@lru_cache(None)
def V(u, e, s):
    if u[k] == 0:
        return 0, ()
    best = (10 ** 9, ())

    def slack(j, extra):
        if j == 0 or u[j - 1] == 0:
            return u[j]
        v1 = (u[j - 2] if j >= 2 else 0) + e[j - 1]
        return min(u[j] - 2 * u[j - 1] + v1 + extra, u[j] - u[j - 1] - 1)
    for H in range(k + 1):
        if u[H] == 0:
            continue
        for sp in ((0, 1) if s > 0 else (0,)):
            if slack(H, sp) < 1 or (sp and slack(H, 0) >= 1):
                continue
            for L in range(H, -1, -1):
                if u[L] == 0 or (L < H and slack(L, 0) < 1):
                    break
                nu_ = list(u); ne = list(e)
                for j in range(L, H + 1):
                    nu_[j] -= 1
                if H < k:
                    ne[H + 1] += 1
                ne[H] = max(0, e[H] - (2 if L < H else 3))
                if L < H:
                    ne[L] = max(0, e[L] - 1)
                ok = True
                for j in range(1, k + 1):
                    if nu_[j] < nu_[j - 1] + (1 if nu_[j - 1] > 0 else 0):
                        ok = False; break
                    if nu_[j - 1] + ne[j] > 0:
                        ne[j] = max(0, min(ne[j], nu_[j] - nu_[j - 1] - 1))
                if not ok:
                    continue
                c, path = V(tuple(nu_), tuple(ne), s - sp)
                c += 1 if H < k else 0
                if c < best[0]:
                    best = (c, ((H, L, bool(sp)),) + path)
    return best


res = {}
for s in range(smax + 1):
    u0 = (0,) + tuple(range(1, k + 1)); e0 = (0,) * (k + 1)
    c, path = V(tuple(range(k + 1)), e0, s)
    pat = [(k, 0, False)] + list(path)
    res[s] = {'d_k': c, 'pattern': pat}
    print('k', k, 'special moves <=', s, ': d_k =', c, ' pattern', pat, flush=True)
json.dump(res, open(out, 'w'))
