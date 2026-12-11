"""Relaxed game on dimension vectors u = (u_0..u_k) with the proved facts (F1)-(F3) of NOTES.md only.

State after the forced first stage (node 0, functional ev_0): u = (0, 1, ..., k).
A move (L, H), 0 <= L <= H <= k, lowers u_j by one for L <= j <= H; cost 1 if H < k.
Allowed iff:
  (V) the new u is a valid dimension vector: u_j >= u_{j-1}, and u_j >= u_{j-1} + 1 if u_{j-1} > 0  [(F1): U+JU in U_j]
  (G) for each level j in [L, H]: u_j (before) > lower bound of dim W_x(j):
        x != 0: u_{j-1} + 1 if u_{j-1} > 0 else 0              [(F3)]
        x = 0 : u_{j-1}                                         [J U_{j-1} has dim u_{j-1}]
  mode 'distinct': node 0 is not used again (distinct nodes);  mode 'zero': node 0 may be used again (a
  relaxation valid also for repeated nodes, since nu kills W_y(H) for every stage, repeated node or not).
Value V(u) = least cost to reach u_k = 0 (dynamic programming, memoized).
usage: python3 relaxed_u.py kmax
"""
import sys
from functools import lru_cache


def solve(k, mode):
    @lru_cache(None)
    def V(u):
        if u[k] == 0:
            return 0
        best = 10 ** 9
        for H in range(k + 1):
            if u[H] == 0:
                continue
            for L in range(H, -1, -1):
                if u[L] == 0:
                    break
                v = list(u)
                for j in range(L, H + 1):
                    v[j] -= 1
                ok = all(v[j] >= v[j - 1] + (1 if v[j - 1] > 0 else 0) for j in range(1, k + 1))
                if not ok:
                    continue
                for zero in ((False, True) if mode == 'zero' else (False,)):
                    good = True
                    for j in range(L, H + 1):
                        um = u[j - 1] if j >= 1 else 0
                        lb = um if zero else (um + 1 if um > 0 else 0)
                        if not u[j] > lb:
                            good = False
                            break
                    if good:
                        best = min(best, (1 if H < k else 0) + V(tuple(v)))
                        break
        return best
    return V(tuple(range(k + 1)))


if __name__ == '__main__':
    kmax = int(sys.argv[1])
    for mode in ('distinct', 'zero'):
        print(mode, 'relaxed d_k, k = 0..%d:' % kmax, [solve(k, mode) for k in range(kmax + 1)], flush=True)
