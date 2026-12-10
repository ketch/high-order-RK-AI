"""mybounds.py: independent recomputation of the stage bounds of ../../growth13/bounds13.py (checker a).

Conditions (those of ../../growth12/count12.py, read from its source and from ../../growth10/count10.py, not imported):
 columns F_5..F_q, rows up to q-1 (p = 2q) or q (p = 2q+1); d_5 = 5 (rows with an end column: 5, plus 1 stage; rows without an
 end column, p odd: 7); increments g_k >= 2; d_9 >= 14 (p >= 18) and d_10 >= 17 (p >= 20); a pair (g_k, g_(k+1)) = (g,h) needs
 min(k, p-k) <= N(g,h), k+1 <= (g+h)^2 + 3(g+h) + 1 (Theorem 1 of superlinear/PROOF.md), not (2,2) for k >= 8, not (2,3) for k >= 13.
 Stage bound: q+1+L(5,q)+L(5,q-1) for p = 2q; q+1+L(5,q)+min(1+L(5,q), L(7,q)) for p = 2q+1; L(s,K) = least d_K from d_5 = s.
Minimization: exact sets of reachable (d, last increment) up to degree 10 (where the floors are), then least d for each last
increment (exact, since no condition depends on d after degree 10). Increments 2..HMAX (HMAX = 20 here, 12 in bounds13.py).
N(g,h): own13.py (no 99-row default) for g+h <= NMAX, and the checked table of [S2]/[CS2] (count_own.better) for comparison.
python3 -B mybounds.py"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent/'step_two'))
import own13, count_own
INF = 10**9
HMAX = 20


def make_ok(N):
    def ok(k, p, g, h):
        if g == 2 and h == 2 and k >= 8: return False
        if g == 2 and h == 3 and k >= 13: return False
        return min(k, p - k) <= N(g, h) and k + 1 <= (g + h)**2 + 3*(g + h) + 1
    return ok


def least(p, s, K, ok):
    if K == 5: return s
    fl = {9: 14, 10: 17} if p >= 20 else {9: 14}
    S = {(s + g, g) for g in range(2, HMAX + 1)}                  # degree 6: (d_6, g_5)
    k = 5                                                          # S holds degree k+1
    while k + 1 < K:
        if k + 2 <= 10:
            S = {(d + h, h) for d, g in S for h in range(2, HMAX + 1) if ok(k, p, g, h) and d + h >= fl.get(k + 2, 0)}
        else:
            m = {}
            for d, g in S:
                for h in range(2, HMAX + 1):
                    if ok(k, p, g, h) and d + h < m.get(h, INF): m[h] = d + h
            S = set((d, h) for h, d in m.items())
        k += 1
    return min(d for d, g in S)


def bound(p, ok):
    q = p//2; a = q + 1 + least(p, 5, q, ok)
    return a + least(p, 5, q - 1, ok) if p % 2 == 0 else a + min(1 + least(p, 5, q, ok), least(p, 7, q, ok))


if __name__ == '__main__':
    R = range(18, 101)
    stored = {int(l.split()[0]): int(l.split()[1]) for l in open(ROOT/'figures/lower_bounds.txt') if l[0] != '#'}
    Tb = {}
    def Nold(g, h):                                                # checked table: count_own.better on the pairs count10 uses
        if not (2 <= g <= 6 and 2 <= h <= min(9, 11 - 2*(g - 2))): return INF
        if (g, h) not in Tb: Tb[(g, h)] = count_own.better(g, h)
        return Tb[(g, h)]
    old = {p: max(bound(p, make_ok(Nold)), stored[p] if p <= 18 else 0) for p in R}
    print('control: old conditions reproduce figures/lower_bounds.txt at orders 18..100:', all(old[p] == stored[p] for p in R),
          [(p, old[p], stored[p]) for p in R if old[p] != stored[p]])
    f = own13.solver(); T = {}
    for NMAX in (12, 14):
        def Nnew(g, h):
            if g + h > NMAX: return INF
            if (g, h) not in T: T[(g, h)] = f(g, h)
            return min(T[(g, h)], Nold(g, h))
        new = {p: max(bound(p, make_ok(Nnew)), stored[p]) for p in R}
        print('NMAX = %d: orders with a better bound (p: stored -> new):' % NMAX, ', '.join('%d: %d -> %d' % (p, stored[p], new[p]) for p in R if new[p] != stored[p]))
        if NMAX == 12: new12 = new
    print('equal for NMAX = 12 and 14:', new == new12)
    exp = '48: 134 -> 135, 49: 138 -> 140, 50: 141 -> 143, 51: 145 -> 147, 52: 148 -> 150, 53: 152 -> 154, 54: 155 -> 157, 55: 159 -> 161, 56: 163 -> 164, 66: 199 -> 200, 67: 203 -> 205, 68: 206 -> 208, 69: 210 -> 212, 70: 213 -> 216, 71: 217 -> 221, 72: 220 -> 224, 73: 224 -> 228, 74: 228 -> 232, 75: 233 -> 237, 76: 236 -> 240, 77: 240 -> 244, 78: 244 -> 249, 79: 249 -> 255, 80: 252 -> 258, 81: 256 -> 262, 82: 260 -> 266, 83: 265 -> 271, 84: 268 -> 275, 85: 272 -> 280, 86: 276 -> 284, 87: 281 -> 289, 88: 285 -> 293, 89: 290 -> 298, 90: 294 -> 302, 91: 299 -> 307, 92: 303 -> 312, 93: 308 -> 318, 94: 312 -> 322, 95: 317 -> 327, 96: 321 -> 331, 97: 326 -> 336, 98: 330 -> 340, 99: 335 -> 345, 100: 340 -> 349'
    got = ', '.join('%d: %d -> %d' % (p, stored[p], new12[p]) for p in R if new12[p] != stored[p])
    print('agrees with logs/bounds13.log of growth13:', got == exp)
    print('without the bound "max with stored": orders where the raw new bound is below the stored one:',
          [p for p in R if bound(p, make_ok(lambda g, h: min(T.get((g, h), INF), Nold(g, h)))) < stored[p]])
