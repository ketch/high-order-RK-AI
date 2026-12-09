"""bounds3a.py: stage bounds for DIRK methods, orders 18 to PMAX (own program, imports nothing).   python3 bounds3a.py PMAX [LOG of the notes]
Least d_j = dim F_j at one end, j <= q' (q' = degree needed), over all sequences of increments with
 type O: d_7 >= 7, increments >= 2 from degree 7 on; type N: d_6 >= 7, increments >= 2 from degree 6 on       (quoted: dirk/lower, dirk/lower2)
 for increments g, h at k, k+1 with k+2 <= p/2:  K <= N*(g,h), K = k (O), k+1 (N), N* = 2gh+2g^2-2g+h for g, h <= 12, no condition otherwise   (quoted: dirk_lower2b, Theorem 3)
 k+1 <= D^2+3D+1, D = g+h, if 2(k+2) <= p-1, or type O and 2(k+2) <= p                                        (quoted: dirk/lower, Theorem 9)
 type O: (g,h) = (2,2) only for k < K0                                                                         (the statement that is checked)
Ends are combined with the table in dirk/lower, Theorem 10.  Not assumed: that the smallest d_(j-1) and d_j are reached by one sequence (each is a lower bound by itself)."""
import sys
from functools import lru_cache
GMAX = 40
def allowed(typ, p, k, g, h, K0):
    if 2*(k+2) > p: return True
    K = k if typ == 'O' else k+1
    if typ == 'O' and (g, h) == (2, 2) and k >= K0: return False
    if g <= 12 and h <= 12 and K > 2*g*h+2*g*g-2*g+h: return False
    if 2*(k+2) <= p-1 or typ == 'O':
        D = g+h
        if k+1 > D*D+3*D+1: return False
    return True
@lru_cache(None)
def least(typ, p, K0, jmax):
    """least d_j for j = start..jmax: shortest paths over the last increment"""
    k0 = 7; d0 = 7
    if typ == 'N': k0 = 6; d0 = 7
    L = {k0: d0}; cur = {None: d0}
    for k in range(k0, jmax):                    # increment from k to k+1
        new = {}
        for g, d in cur.items():
            for h in range(2, GMAX+1):
                if g is not None and not allowed(typ, p, k-1, g, h, K0): continue
                if d+h < new.get(h, 10**9): new[h] = d+h
        cur = new; L[k+1] = min(cur.values())
    return L
def ends(p, K0):
    q = p//2; O = least('O', p, K0, q); N = least('N', p, K0, q)
    if p % 2: return (q+1+2*O[q]+1, q+1+O[q]+N[q], q+1+2*N[q])
    return (q+1+O[q]+O[q-1], q+1+O[q]+N[q-1], q+N[q]+N[q-1])
def main():
    P = int(sys.argv[1]); out = {}
    print('   p  K0=15 K0=12 K0=11 K0=10 K0=9 K0=8   ends OO, ON, NN for K0 = 11')
    for p in range(18, P+1):
        e = {K0: ends(p, K0) for K0 in (99, 12, 11, 10, 9, 8)}; out[p] = e
        print('%4d  %5d %5d %5d %5d %5d %5d   %s' % ((p,)+tuple(min(e[K]) for K in (99, 12, 11, 10, 9, 8))+(e[11],)))
    if len(sys.argv) > 2:
        n = bad = 0
        for line in open(sys.argv[2]):
            w = line.replace(',', ' ').replace('(', ' ').replace(')', ' ').split()
            if len(w) == 8 and w[0].isdigit():
                v = list(map(int, w)); e = out.get(v[0])
                if e is None: continue
                n += 1; mine = [min(e[99]), min(e[11]), min(e[12]), min(e[10])]+list(e[11])
                if mine != v[1:]: bad += 1; print('DIFFERENT', v, mine)
        print('compared with the log of the notes (known, K0 = 11, 12, 10, the three types of ends): %d orders, %d different' % (n, bad))
main()
