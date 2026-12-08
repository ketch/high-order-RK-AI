"""Remark of the checker (not a claim of the notes): the same count for other (g,h), and the stage bounds that would follow.
N*(g,h) = max(largest number of new stages with all rules, 4 + largest number if the first a-stage is old, window rules).
If K > N*(g,h) and K >= 15, then (d_(k+1)-d_k, d_(k+2)-d_(k+1)) is not (g,h).   usage: python3 more.py"""
from mycount import maxnew
from mybounds import dims, bound, delta9
from functools import lru_cache
@lru_cache(None)
def N(g, h): return max(maxnew(g, h)[0], 4+maxnew(g, h, first='old', lemma5=None, lemma6=None, xrule=False)[0])
def least(typ, p, G=12):
    q = p//2; o = 1 if typ == 'O' else 0; d6 = 5 if typ == 'O' else 7
    cur = {g: d6+g for g in range(2, G)}; out = {5: 3 if typ == 'O' else 5, 6: d6, 7: d6+2}
    for k in range(6, q-1):
        K = k+1-o; new = {}
        for g, d in cur.items():
            for h in range(2, G):
                if K >= 15 and K > N(g, h): continue
                if g+h < delta9(k) and (2*(k+2) <= p-1 or typ == 'O'): continue
                new[h] = min(new.get(h, 10**9), d+h)
        cur = new; out[k+2] = min(cur.values())
    return out
def stages(p):
    q = p//2; O, M = least('O', p), least('N', p)
    if p % 2: return min(q+2+2*O[q], q+1+O[q]+M[q], q+1+2*M[q])
    return min(q+1+O[q]+O[q-1], q+1+O[q]+M[q-1], q+M[q]+M[q-1])
if __name__ == '__main__':
    print('N*(g,h):', {(g, h): N(g, h) for g in range(2, 5) for h in range(2, 6)})
    print('p: notes -> with all pairs (g,h)')
    print({p: (min(bound(p).values()), stages(p)) for p in list(range(34, 64))+[80, 100]})
