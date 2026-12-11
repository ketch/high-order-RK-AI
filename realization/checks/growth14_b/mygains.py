"""mygains.py (checker B of growth14): own implementation of the capped count and of the stage-bound minimization.

Definition of the count: the event model of ../../growth13/count13.py (events A+, A0, r+, rd, B+, Bd, B0, rules L1, L2,
L3, L4, (a), (b), 'last', 'm2', 'm3', 'l45', 'fxi', 'abr').  The minimization is my own: a FORWARD search over
(state, budget) pairs, where budget = least remaining number of new stages allowed by the caps met so far (each cap is
applied on arrival at a state with no alpha left, and, for caps (kappa, True), no beta left).  count13 instead uses a
backward recursion that truncates values; the two agree if the code is right (a valid path can always be shortened).

Stage bounds: exact reachable sets of (d_k, g_(k-1)) (no pruning), the bound formula of bounds13.bound, floors
d_9 >= 14 (and d_10 >= 17 for p >= 20), no growth (2,2) for k >= 8, no growth (2,3) for k >= 13, and
N = min(own table for g+h <= 12, N1, N2) with N1, N2 from ../../growth10/count10.py (older checked tables).
python3 mygains.py NAME ...      NAME in CANDS"""
import sys, heapq, time
from pathlib import Path
INF = 10**9

def count_table(rows=None, caps=None, flags=('last', 'm2', 'm3', 'l45', 'fxi', 'abr'), gmax=10, sum_max=12):
    flags = set(flags); rows = dict(rows or {})
    if 'm2' in flags: rows[(2, 2)] = min(rows.get((2, 2), INF), 7)
    if 'm3' in flags: rows[(2, 3)] = min(rows.get((2, 3), INF), 11)
    caps = dict(caps or {})

    def legal(X, kap, free, bl, bused, run, run0, au, nrows):
        lim = 2*kap + 1 if X else 2*kap
        if run > lim: return False
        if kap == 0 and run0 > 1: return False
        if not X:
            if au == 1 and nrows > 3: return False
            if bused == 1 and nrows - au > 2: return False
            if nrows > rows.get((au, bused), INF): return False
        return True

    def capval(X, kap, free, bl):
        c = INF
        if free == 0:
            if 'l45' in flags and kap == 1: c = min(c, 2 if bl == 0 else 4)
            if (kap, bl == 0) in caps: c = min(c, caps[(kap, bl == 0)])
        return c

    def succ(st):
        X, kap, free, bl, bused, run, run0, au, nrows, fxi = st
        out = []
        if free:
            out.append((1, (X, kap + 1, free - 1, bl, bused, 0, 0, None if X else au + 1, None if X else nrows + 1, fxi)))
            out.append((0, (1, kap, free - 1, bl, bused, 0, 0, None, None, fxi)))
        if not X and kap == 0:
            return out
        for isb in (0, 1):
            if isb and bl == 0: continue
            if not isb and bused == 0: continue
            if isb and bl == 1 and free and 'last' in flags: continue
            bl2, bu2 = bl - isb, bused + isb
            fx = fxi or ('fxi' in flags and not X and not isb and au == 1 and bused == 1 and nrows == 2)
            out.append((1, (X, kap, free, bl2, bu2, 0 if isb else run + 1, run0 + 1, au, None if X else nrows + 1, fx)))
            if kap:
                bad = (not X and not isb and 'm2' in flags and au == 2 and bused == 2 and nrows + 1 > 7)
                bad = bad or (not X and not isb and 'abr' in flags and au == 1 and bused == 1 and nrows == 2)
                if not bad:
                    out.append((0, (1, kap - 1, free, bl2, bu2, 0, 0, None, None, fxi)))
            if X and isb:
                out.append((0, (X, kap, free, bl2, bu2, 0, run0, au, nrows, fxi)))
        return out

    def N(g, h):
        start = (0, 0, g, h, 0, 0, 0, 0, 0, False)
        key = lambda st: (-st[2], -st[3], -st[1], st[6])
        best = {}                     # (state, budget) -> most new stages on a path reaching it
        heap = [(key(start), start, INF)]
        best[(start, INF)] = 0
        done = set(); ans = 0
        while heap:
            _, st, B = heapq.heappop(heap)
            if (st, B) in done: continue
            done.add((st, B)); cnt = best[(st, B)]; ans = max(ans, cnt)
            if st[9] and st[1] == 0: continue                        # (Q3) terminal: x = 0 from here
            B2 = min(B, capval(st[0], st[1], st[2], st[3]))
            for w, t in succ(st):
                if not legal(t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7], t[8]): continue
                if w > B2: continue
                nb = B2 - w if B2 < INF else INF
                kk = (t, nb)
                # predecessor keys are strictly smaller: the heap order is topological
                assert key(t) > key(st), (st, t)
                if best.get(kk, -1) < cnt + w:
                    best[kk] = cnt + w
                    heapq.heappush(heap, (key(t), t, nb))
        return ans

    return {(g, h): N(g, h) for g in range(2, gmax + 1) for h in range(2, gmax + 1) if g + h <= sum_max}


def make_bounds(T, N1, N2, stored, gmax=12):
    def N(g, h): return min(T.get((g, h), INF), N1(g, h), N2(g, h))
    def ok(k, p, g, h):
        if g == 2 and h == 2 and k >= 8: return False
        if g == 2 and h == 3 and k >= 13: return False
        return min(k, p - k) <= N(g, h) and k + 1 <= (g + h)**2 + 3*(g + h) + 1
    def least(p, s, K, fl):
        if K == 5: return s
        cur = {(s + g, g) for g in range(2, gmax + 1) if s + g >= fl.get(6, 0)}       # (d_6, g_5)
        for k in range(5, K - 1):                                                    # build d_(k+2)
            nxt = set()
            for d, g in cur:
                for h in range(2, gmax + 1):
                    if d + h >= fl.get(k + 2, 0) and ok(k, p, g, h): nxt.add((d + h, h))
            cur = nxt
        return min(d for d, g in cur)
    def bound(p):
        fl = {9: 14, 10: 17} if p >= 20 else {9: 14}
        q = p//2; a = q + 1 + least(p, 5, q, fl)
        b = a + least(p, 5, q - 1, fl) if p % 2 == 0 else a + min(1 + least(p, 5, q, fl), least(p, 7, q, fl))
        return max(b, stored[p])
    return {p: bound(p) for p in range(18, 101)}, N

CANDS = {'base': {}}
for cc in (15, 13, 11): CANDS['r24_%d' % cc] = dict(rows={(2, 4): cc})
for cc in (9, 7): CANDS['r3any_%d' % cc] = dict(rows={(3, h): cc for h in range(0, 10)})
for cc in (6, 5, 4): CANDS['cap2T_%d' % cc] = dict(caps={(2, True): cc})
for cc in (9, 8): CANDS['cap2F_%d' % cc] = dict(caps={(2, False): cc})
for cc in (6, 5): CANDS['r3any_9+cap2T_%d' % cc] = dict(rows={(3, h): 9 for h in range(0, 10)}, caps={(2, True): cc})
CANDS['H1_k23'] = dict(caps={(2, True): 4, (3, True): 6})
CANDS['H1_all'] = dict(caps={(kk, True): 2*kk for kk in range(2, 12)})
CANDS['H1_k2only'] = dict(caps={(2, True): 4})
CANDS['H1_k3only'] = dict(caps={(3, True): 6})

if __name__ == '__main__':
    root = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(root/'realization/growth10')); sys.dont_write_bytecode = True
    import count10 as c
    stored = {int(l.split()[0]): int(l.split()[1]) for l in open(root/'figures/lower_bounds.txt') if l[0] != '#'}
    gmax = 12
    args = sys.argv[1:]
    if args and args[0].startswith('gmax='): gmax = int(args[0][5:]); args = args[1:]
    T0 = count_table(); b0, _ = make_bounds(T0, c.N1, c.N2, stored, gmax)
    print('control base: own bounds == stored table at 18..100:', all(b0[p] == stored[p] for p in b0),
          [p for p in b0 if b0[p] != stored[p]], flush=True)
    for nm in args:
        t0 = time.time()
        T = count_table(**CANDS[nm]); b, N = make_bounds(T, c.N1, c.N2, stored, gmax)
        diff = [(p, b0[p], b[p]) for p in b if b[p] != b0[p]]
        print('%-20s' % nm, ' '.join('N%d%d=%d' % (g, h, N(g, h)) for g, h in [(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2)]),
              '| improved %d, sum %d, first %s, p60 %d p80 %d p100 %d  (%.0fs)' % (len(diff), sum(n - o for _, o, n in diff),
              diff[0] if diff else '-', b[60], b[80], b[100], time.time() - t0), flush=True)
        if nm.startswith('H1'):
            print('   improved orders:', ', '.join('%d: %d -> %d' % x for x in diff), flush=True)
