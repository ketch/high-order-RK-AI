"""Stage lower bounds for explicit RKN methods: Lemmas 1-3, Theorem 3 (../NOTES.md) and Lemma G (NOTES.md here).
Usage: python3 count_G.py [pmax] [v]
"""
import sys

def delta_min(j):
    dl = 0
    while (dl + 1) * (dl + 6) < j + 1:
        dl += 1
    return dl

def mins(p, start, useG=True, useT3=True, j0=None):
    """Lower bounds on d_0..d_{p+2} for one end. start: START (columns) or END (rows)."""
    K = p + 2
    d = [0] * (K + 1)
    if j0 is None:
        j0 = 1 if start else 0
    uniq = lambda l: 2 * l <= p - 1 or (start and 2 * l <= p)
    for k in range(2, K + 1):
        v = d[k - 1]                                   # monotone
        if k == 2 and not start:
            v = max(v, 1)                              # Lemma 2
        if k >= 3 and 1 <= k - 2 <= p - 1:
            v = max(v, d[k - 2] + 1)                   # Lemma 1
        if useG and j0 + 3 <= k - 2 <= p - 4:
            v = max(v, d[k - 2] + 2)                   # Lemma G
        if useT3 and k >= 4 and uniq(k):
            v = max(v, d[k - 4] + delta_min(k - 4))    # Theorem 3
        d[k] = v
    return d

def bound(p, useG=True, useT3=True, verbose=False):
    worst, warg = None, None
    for start in (False, True):
        for end in (False, True):
            d = mins(p, start, useG, useT3)
            dh = mins(p, end, useG, useT3)
            best, arg = 0, None
            for l in range(0, p):
                k = p - 1 - l
                uE = 2 * l <= p - 1 or (start and 2 * l <= p)
                uEh = 2 * k <= p - 1 or (end and 2 * k <= p)
                en = end and (2 * l <= p - 2 or (2 * l == p - 1 and start))
                e1 = start and (2 * k <= p - 2 or (2 * k == p - 1 and end))
                if uE:
                    v = l + 1 + d[l] + (1 if en else 0) + dh[k]
                    if v > best:
                        best, arg = v, ('I', l, k)
                if uEh:
                    v = d[l] + k + 1 + dh[k] + (1 if e1 else 0)
                    if v > best:
                        best, arg = v, ('II', l, k)
            if verbose:
                print(f'  p={p} START={start} END={end}: {best} via {arg}; d={d[:p//2+2]} dh={dh[:p//2+2]}')
            if worst is None or best < worst:
                worst, warg = best, (start, end, arg)
    return worst, warg

if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    v = len(sys.argv) > 2
    prev = 0
    for p in range(3, pmax + 1):
        old = max(bound(p, useG=False)[0], p - 1)
        new, arg = bound(p, verbose=v)
        new = max(new, old, prev)   # monotonicity S(p) >= S(p-1)
        prev = new
        print(p, old, new, arg)
