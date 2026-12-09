# Case list of dirk/lower3, Section 7, from the statements of the lemmas, and the stage bounds.  Own program; nothing imported from the notes.
import sys
from functools import lru_cache

def cases(drop=()):
    """Largest k (number of new stages).  Goes through all orders of stages with X = 0, then all ways to continue.
    drop: refinements that are left out."""
    res = {}
    def put(key, val, seq):
        if val > res.get(key, (-1, ''))[0]: res[key] = (val, seq)
    L3, L4, L4two = (4 if 'L3' in drop else 3), (6 if 'L4' in drop else 5), 9        # x after b = 2, no a left; 0, 1, 2 b-stages left
    def b2(nbleft): return (L3, L4, L4two)[nbleft]
    def b1(naleft, nbleft):            # b = 1, W = t^dP_m; [L2], Lemma 4 (ii): one new stage, or two if the second one kills W
        best = 2
        if naleft:                     # 0 or 1 new stage, then the a-stage: new -> b = 2; old -> b = 1 again
            best = max(best, 1+1+b2(nbleft) if naleft == 1 else 1+1+max(b2(nbleft), 0))
            best = max(best, 1+b1(naleft-1, nbleft))
        return best
    def allowed(s):                    # s: orders of the stages so far, X = 0
        a, b, c = s.count('a'), s.count('b'), s.count('c')
        if a > 2 or b > 2 or s[0] != 'a': return False
        t = s.replace('a', '')
        if t and t[0] != 'b': return False                                   # fact (b)
        if b == 1 and b+c > 3: return False                                  # [L2], Lemma 5
        if a == 1 and b == 2 and not (len(s) <= 4 or s == 'abcbc'): return False     # Lemma 5
        if a == 2 and b == 2 and len(s) > 8: return False                    # Lemma 6
        return True
    todo = ['a']; seen = 0
    while todo:
        s = todo.pop(); seen += 1
        a, b, c = s.count('a'), s.count('b'), s.count('c'); r = len(s); al, bl = 2-a, 2-b
        put(('X = 0 always', a, b), r, s)
        for t in 'abc':
            if allowed(s+t): todo.append(s+t)
        if al:                          # old a-stage; kappa stays 1, b = 2
            v = b2(bl)
            if s == 'abcbc' and 'five' not in drop: v = 1                    # W = t^2P_m, Lemma 3 (i)
            put(('old a', a, b), r+v, s)
        for t in 'bc':                  # down stage
            if t == 'b' and not bl: continue
            if t == 'c' and not b: continue                                  # fact (b)
            nb = bl-(t == 'b')
            if a == 2: v = b2(nb)
            else:
                v = b1(al, nb)
                if b == 1 and b+c == 3 and 'I0' not in drop: v = 0           # I_0(xi) kills W = t^dP_m
            if a == 2 and b == 2 and r == 8 and v == 3 and 'eight' not in drop: v = 2     # Lemma 6
            put(('down '+t, a, b), r+v, s)
    # the first a-stage is old: b = 1, W = T_k.  (Second a-stage directly, or after at most one new stage; then the first b-stage is used.)
    put(('first a old', 0, 0), max(1+b2(2), 1+1+b2(1), 1+b1(0, 2)), '')
    return res, seen

def Nstar(g, h): return 2*g*h+2*g*g-2*g+h          # dirk_lower2b/CHECK.md, Section 3; used for 2 <= g, h <= 12

def dims(q, p, typ, k22):
    """smallest d_q at an end of the given type, order p; k22: (2,2) excluded at type O from this k on (None: only by N*)."""
    k0, d0 = (7, 7) if typ == 'O' else (6, 7)
    if q <= k0: return d0-2*(k0-q) if typ == 'O' else max(q-1, 2*q-5)
    G = 40
    cur = {g: d0+g for g in range(2, G)}            # d_(k0+1), by last increment
    for k in range(k0, q-1):                        # increments g (k -> k+1), h (k+1 -> k+2)
        K = k if typ == 'O' else k+1; new = {}
        for g, d in cur.items():
            for h in range(2, G):
                if g <= 12 and h <= 12 and K > Nstar(g, h): continue
                D = g+h
                if (2*(k+2) <= p-1 or (typ == 'O' and 2*(k+2) <= p)) and k+1 > D*D+3*D+1: continue
                if typ == 'O' and k22 is not None and k >= k22 and g == h == 2: continue
                if d+h < new.get(h, 10**9): new[h] = d+h
        cur = new
    return min(cur.values())

def bound(p, k22, detail=False):
    q = p//2; f = lambda j, t: dims(j, p, t, k22)
    if p % 2: c = {'OO': q+2+2*f(q, 'O'), 'ON': q+1+f(q, 'O')+f(q, 'N'), 'NN': q+1+2*f(q, 'N')}
    else: c = {'OO': q+1+f(q, 'O')+f(q-1, 'O'), 'ON': q+1+f(q, 'O')+f(q-1, 'N'), 'NN': q+f(q, 'N')+f(q-1, 'N')}
    m = min(c.values()); return (m, [t for t in c if c[t] == m]) if detail else m

if __name__ == '__main__':
    res, seen = cases(); print('orders of stages with X = 0:', seen)
    for key in sorted(res): print('  %-14s a used %d, b used %d: k <= %2d   rows before: %s' % (key+res[key]))
    print('largest k:', max(v for v, _ in res.values()))
    for d in ('eight', 'I0', 'five', 'L3', 'L4'):
        r, _ = cases((d,)); print('  without refinement %-6s largest k = %d' % (d, max(v for v, _ in r.values())))
    P = range(18, 101)
    old = {p: bound(p, None) for p in P}; new = {p: bound(p, 11, True) for p in P}
    print('p: before, with Theorem 1, types of the ends where the minimum is attained')
    for p in P: print(p, old[p], new[p][0], ' '.join(new[p][1]))
    for k in (8, 9, 10): print('(2,2) excluded from k = %d: ' % k, [(p, bound(p, k)) for p in range(18, 34)])
