"""Bounds recomputed from the dimensions of Lemmas 4 and E and the counts in the proof of Theorem 10 (own code), the formulas of Theorems 6, 10, 11 and Corollary 6', weaker variants, comparison with the numbers in ../../dirk/LEADS.md [quoted]."""
from lib import lower, Delta
up = [1,1,2,3,4,5,7,8,10,12,14,15,18,21,24,27,30,34,38,42]; zl = [1,1,2,3,4,5,7,8,10,11,13,15,18,19,21,22,24,25,27,29]; sup = [1,1,2,3,5,7,9,11,13,17,20,23,26,30,34,38,43,48,54,59]
def count(p, dO, dN):
    q = p//2; O, N = dO(p), dN(p)
    if p % 2: return min(q+2+2*O[q], q+1+O[q]+N[q], q+1+2*N[q]) if q else 1
    return min(q+1+O[q]+O[q-1], q+1+O[q]+N[q-1], q+N[q]+N[q-1])
L = lambda t: (lambda p: lower(t, p)); low4 = lambda t: (lambda p: lower(t, 11 - p % 2)[:p//2+1] if p < 12 else [max(0, k-2 if t == 'O' else k-1) for k in range(p//2+1)])
def var(t, seq, start):                                   # dimensions seq, then +2 per degree from `start` on
    def f(p):
        d = list(seq[:p//2+1])
        while len(d) <= p//2: d.append(d[-1]+2)
        return d
    return f
full = lambda p: count(p, L('O'), L('N')); thm10 = lambda p: count(p, low4('O'), low4('N'))
B_only = lambda p: count(p, var('O', [0,0,0,1,2,3,4,5], 7), var('N', [0,0,1,2,3,4,5], 6))             # Lemma B(i) only
BD = lambda p: count(p, var('O', [0,0,0,1,2,3,5,6], 7), var('N', [0,0,1,2,3,4,6], 6))                  # Lemmas B, C, D, without the last step of Lemma E
for p in range(1, 61):
    q = p//2; assert thm10(p) == {1: 1, 2: 1, 3: 2, 4: 3}.get(p, 3*q-2 if p % 2 else 3*q-4)
    if p >= 12: assert full(p) == (5*q-12 if p % 2 else 5*q-15)
print(' p  Thm10  Lemma B only  B,C,D  Thm 11 | Zhang lower, upper | Thm 6, SDIRK upper')
for p in range(1, 21):
    q = p//2; t6 = q+1+2*(q*q//4) if p % 2 else q*(q+1)//2; t11 = full(p) if p >= 12 else thm10(p); assert t11 <= up[p-1] and t6 <= sup[p-1] and (p != 10 or t11 <= 11)
    for z in range(q+2): m = max(q-z, 0); assert (q+1+2*(m*m//4) if p % 2 else q+m*(m-1)//2) <= t6
    print(f'{p:2d} {thm10(p):5d} ' + (f'{B_only(p):10d} {BD(p):9d} {t11:7d}' if p >= 12 else f'{"":20s}{t11:8d}') + f'  | {zl[p-1]:5d} {up[p-1]:6d}       | {t6:4d} {sup[p-1]:4d}')
# Theorem 9 combined with Lemma E: first order at which it improves the bound (NOTES.md says p = 62)
def with9(t):
    def f(p):
        d = []; u = p//2 if t == 'O' else (p-1)//2
        for k in range(p//2+1):
            x = lower(t, p)[k] if k <= 7 else max(d[-1]+2, lower(t, p)[k])
            if k >= 8 and k <= p-5: x = max(x, d[-1]+2)
            if 2 <= k <= u: x = max(x, d[k-2]+Delta(k-2))
            d.append(x)
        return d
    return f
w9 = lambda p: count(p, with9('O'), with9('N')); first = next(p for p in range(12, 200) if w9(p) > full(p)); print('Theorem 9 first improves the bound at p =', first, ' values at 62, 63, 80, 100, 200:', [w9(p) for p in (62, 63, 80, 100, 200)]); assert first == 62
