"""Relaxed game on (u, v), v_j = dim Delta(U_j) (NOTES.md, (F5)-(F7)), distinct nodes.

State after the forced first stage: u_j = j, v_j = j-1 (v_0 = 0).  A move (L, H) (cost 1 if H < k):
  u_j -= 1 for L <= j <= H;
  v_j -= 1 for L < j <= H                                  [(F7), proved: exact for L < j < H, a lower bound on the drop at j = H]
  v_j unchanged for j = L and j > H (the player keeps v as large as allowed: the game is monotone in v)
  validity, proved: u_(j-1) <= v_j, and v_j <= u_j - 1 if v_j > 0 (Delta(U) + J Delta(U) in U); v is lowered to meet it.
Legality: at every level j in [L, H] the slack must be >= 1, where the slack is bounded above by
   sigma_j = u_j - 2u_(j-1) + v_(j-1) + E      if u_(j-1) > 0,   sigma_j = u_j if u_(j-1) = 0,
and E is the allowance for special nodes:
   E = 0: conjecture C1 (generic slack = u_j - 2u_(j-1) + v_(j-1)) AND no special node ever used: [H]
   E = e > 0: every node may have up to e more slack than the generic one at every level (relaxation of the specials).
The v-update at j = H uses the least proved drop (1 if L < H, else 0), which favors the player (a relaxation).
usage: python3 relaxed_uv.py kmax E [E ...]
"""
import sys
from functools import lru_cache


def solve(k, E):
    @lru_cache(None)
    def V(state):
        u, v = state[:k + 1], state[k + 1:]
        if u[k] == 0:
            return 0, ()
        best = (10 ** 9, ())

        def sig(j):
            if j == 0 or u[j - 1] == 0:
                return u[j]
            um2 = u[j - 2] if j >= 2 else 0
            return min(u[j] - 2 * u[j - 1] + v[j - 1] + E, u[j] - u[j - 1] - 1)
        for H in range(k + 1):
            if u[H] == 0 or sig(H) < 1:
                continue
            for L in range(H, -1, -1):
                if u[L] == 0 or sig(L) < 1:
                    break
                nu_ = list(u); nv = list(v)
                for j in range(L, H + 1):
                    nu_[j] -= 1
                for j in range(L + 1, H + 1):
                    nv[j] -= 1
                ok = True
                for j in range(1, k + 1):
                    if nu_[j] < nu_[j - 1] + (1 if nu_[j - 1] > 0 else 0):
                        ok = False; break
                    hi = nu_[j] - 1 if nu_[j] > 0 else 0
                    if nv[j] > hi:
                        nv[j] = hi
                    if nv[j] < nu_[j - 1]:
                        ok = False; break
                if not ok:
                    continue
                c, path = V(tuple(nu_) + tuple(nv))
                c += 1 if H < k else 0
                if c < best[0]:
                    best = (c, ((L, H),) + path)
        return best
    u0 = tuple(range(k + 1)); v0 = (0,) + tuple(range(k))
    r = V(u0 + v0)
    return r, V.cache_info().currsize


if __name__ == '__main__':
    kmax = int(sys.argv[1])
    for e in sys.argv[2:]:
        E = int(e)
        res = [solve(k, E) for k in range(kmax + 1)]
        print('E =', E, ' relaxed d_k, k = 0..%d:' % kmax, [r[0][0] for r in res], ' states', res[-1][1], flush=True)
        print('   moves (L,H) at k = %d:' % kmax, res[-1][0][1], flush=True)
