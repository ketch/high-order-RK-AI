"""Relaxed game on (u, eps), eps_j = v_j - u_(j-1) (NOTES.md (F5)-(F8)), distinct nodes.

State after the first stage: u_j = j, eps_j = 0.  A move (L, H) (cost 1 if H < k):
  legal iff for every j in [L, H]: u_(j-1) = 0, or slack_j >= 1 with
     slack_j = min(u_j - 2u_(j-1) + v_(j-1) + S_j, u_j - u_(j-1) - 1),  v_(j-1) = u_(j-2) + eps_(j-1)
     S_j = special allowance: 'nosp' -> 0; 'half' -> floor((u_(j-1) - v_(j-1)) / 2)   (facet (3) of facets7.txt [H])
  update:  u_j -= 1 on [L, H];  eps_(H+1) += 1 [P];  eps_j unchanged for L < j < H [P];
           eps_H -> max(0, eps_H - 2) if L < H, max(0, eps_H - 3) if L = H      ('gen': the generic drop [H, data])
           eps_L -> max(0, eps_L - 1) if L < H                                    ('gen')
           with 'exc': the player may instead keep one more (eps_H -> gen + 1 <= eps_H; eps_L unchanged), as seen rarely in the data
           (the proved ranges are eps_H - 2 <= eps_H' <= eps_H for L < H, eps_H - 3 <= eps_H' for L = H, eps_L - 1 <= eps_L', (F8));
           'prv': the player keeps eps_H and eps_L (the proved ranges allow it): a valid relaxation given C1 and the allowance S.
  validity [P]: eps_j <= u_j - u_(j-1) - 1 when v_j > 0 (eps is lowered to meet it); u_j >= u_(j-1) + 1 when u_(j-1) > 0.
usage: python3 relaxed_eps.py kmax mode [mode ...]     mode = <nosp|half>,<gen|exc|prv>
"""
import sys
from functools import lru_cache


def solve(k, sp, dr):
    @lru_cache(None)
    def V(st):
        u, e = st[:k + 1], st[k + 1:]
        if u[k] == 0:
            return 0, ()
        best = (10 ** 9, ())

        def slack(j):
            if j == 0 or u[j - 1] == 0:
                return u[j]
            v1 = (u[j - 2] if j >= 2 else 0) + e[j - 1]
            S = 0 if sp == 'nosp' else (u[j - 1] - v1) // 2
            return min(u[j] - 2 * u[j - 1] + v1 + S, u[j] - u[j - 1] - 1)
        for H in range(k + 1):
            if u[H] == 0 or slack(H) < 1:
                continue
            for L in range(H, -1, -1):
                if u[L] == 0 or slack(L) < 1:
                    break
                opts = []
                for keep in ((0, 1) if dr == 'exc' else (0,)):
                    nu_ = list(u); ne = list(e)
                    for j in range(L, H + 1):
                        nu_[j] -= 1
                    if H < k:
                        ne[H + 1] += 1
                    if dr != 'prv':
                        g = max(0, e[H] - (2 if L < H else 3))
                        ne[H] = min(e[H], g + keep)
                        if L < H:
                            ne[L] = e[L] if keep else max(0, e[L] - 1)
                    opts.append((nu_, ne))
                for nu_, ne in opts:
                    ok = True
                    for j in range(1, k + 1):
                        if nu_[j] < nu_[j - 1] + (1 if nu_[j - 1] > 0 else 0):
                            ok = False; break
                        if nu_[j - 1] + ne[j] > 0:
                            ne[j] = max(0, min(ne[j], nu_[j] - nu_[j - 1] - 1))
                    if not ok:
                        continue
                    c, path = V(tuple(nu_) + tuple(ne))
                    c += 1 if H < k else 0
                    if c < best[0]:
                        best = (c, ((L, H),) + path)
        return best
    r = V(tuple(range(k + 1)) + (0,) * (k + 1))
    return r


if __name__ == '__main__':
    kmax = int(sys.argv[1])
    for mode in sys.argv[2:]:
        sp, dr = mode.split(',')
        res = [solve(k, sp, dr) for k in range(kmax + 1)]
        print(mode, ' relaxed d_k, k = 0..%d:' % kmax, [r[0] for r in res], flush=True)
        print('   moves (L,H) at k = %d:' % kmax, res[-1][1], flush=True)
