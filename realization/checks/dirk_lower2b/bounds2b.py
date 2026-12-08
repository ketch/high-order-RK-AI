"""bounds2b.py: stage bounds for DIRK methods from the numbers N*(g,h) of count2b.py (CHECK.md, Section 4).   python3 bounds2b.py [PMAX] [FILE]
FILE (optional): the bounds of variant "all" are written there, lines "p bound", p = 34..PMAX.
Variants: old     growth >= 2 and Theorem 9 of dirk/lower ("item 50") only, d_6 >= 7 at ends of type N
          (2,2)   also K <= 14 for (g,h) = (2,2)   (Theorem 1 of dirk/lower2)
          all     also K <= N*(g,h) for all g, h in 2..12
          all+h   also h <= 2g+1
"""
import sys
from count2b import walk
INF = 10**9; R = range(2, 60)
Nst = {(g, h): max(walk(g, h), 4+walk(g, h, True)) for g in range(2, 13) for h in range(2, 13)}

def dims(typ, p, var):
    """least possible d_j, 7 <= j <= p//2, at an end of type typ.  State: the last increment."""
    q = p//2
    k0, d0 = (7, 7) if typ == 'O' else (6, 7)         # [D], Lemma E: d_7 >= 7, growth >= 2 from k = 7 (O); Theorem 2: d_6 >= 7, growth >= 2 from k = 6 (N)
    out = {6: 5 if typ == 'O' else 7, 5: 3 if typ == 'O' else 5}
    out[k0] = d0; cur = {g: d0+g for g in R}          # cur[g] = least d_(k+1) with d_(k+1)-d_k = g
    if k0+1 <= q: out[k0+1] = min(cur.values())
    for k in range(k0, q-1):                          # the pair (g,h) at k; k+2 <= q
        K = k if typ == 'O' else k+1
        uniq = 2*(k+2) <= (p if typ == 'O' else p-1)  # needed for Theorem 9
        new = {}
        for g, d in cur.items():
            for h in R:
                D = g+h
                if uniq and k+1 > D*D+3*D+1: continue
                if var == '(2,2)' and (g, h) == (2, 2) and K > 14: continue
                if var.startswith('all') and K > Nst.get((g, h), INF): continue
                if var == 'all+h' and h > 2*g+1: continue
                if d+h < new.get(h, INF): new[h] = d+h
        cur = new; out[k+2] = min(cur.values())
    for j in range(k0+1, q+1): assert out[j] < d0+2*(j-k0-1)+60   # increments >= 60 (outside R) cannot give a smaller d_j
    return out

def bound(p, var):
    q = p//2; O = dims('O', p, var); N = dims('N', p, var)
    if p % 2: r = (q+1+2*O[q]+1, q+1+O[q]+N[q], q+1+2*N[q])
    else: r = (q+1+O[q]+O[q-1], q+1+O[q]+N[q-1], q+N[q]+N[q-1])
    return min(r), r

if __name__ == '__main__':
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    print('N*(g,h) < 50:', ' '.join('(%d,%d):%d' % (g, h, n) for (g, h), n in sorted(Nst.items()) if n < 50))
    print('   p  5q-15/-12   old  (2,2)   all  all+h | all: OO ON NN')
    lines = []
    for p in range(12, P+1):
        lin = 5*(p//2)-(12 if p % 2 else 15)
        b = [bound(p, v)[0] for v in ('old', '(2,2)', 'all', 'all+h')]
        if p <= 33: assert b == [lin]*4
        assert b[0] <= b[1] <= b[2] <= b[3]
        print('%4d %8d %8d %6d %5d %6d | %s%s' % (p, lin, *b, ' '.join(map(str, bound(p, 'all')[1])), '  *' if b[2] > b[1] else ''))
        if p >= 34: lines.append('%d %d\n' % (p, b[2]))
    print('variants all and all+h differ at p =', [p for p in range(12, P+1) if bound(p, 'all')[0] != bound(p, 'all+h')[0]])
    for t in 'ON': print('least d_j, type %s, p = %d, variant all:' % (t, P), ' '.join('%d:%d' % x for x in sorted(dims(t, P, 'all').items())))
    if len(sys.argv) > 2: open(sys.argv[2], 'w').writelines(lines)
