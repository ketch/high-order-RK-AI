"""Stand-alone check of the datum_m*_F*.txt files, integers only, no shared code: rescale to eta = 1, check c = A1 and b w 1 = l_m(w^ 1) for all 255 words |w| <= 7.   Run: python3 verify_datum.py"""
from itertools import product
from math import factorial
for m, P in ((2, 79), (3, 1613), (4, 23)):
    X = [l.split() for l in open(f'datum_m{m}_F{P}.txt') if l[0] != '#']; g = lambda k: [[int(x) for x in l[1:]] for l in X if l[0] == k]
    (c,), (e,), (b,), A = g('c'), g('eta'), g('b'), g('A'); s = 10; assert len(A) == s and all(e) and P > m + 8
    A = [[A[i][j]*e[j]*pow(e[i], -1, P) % P for j in range(s)] for i in range(s)]; b = [x*y % P for x, y in zip(b, e)]
    assert all(A[i][j] == 0 for i in range(s) for j in range(i, s)) and all((sum(A[i]) - c[i]) % P == 0 for i in range(s)); bad = [0]*9
    for L in range(9):
        for w in product((0, 1), repeat=L):
            v, q = [1]*s, 1                                                    # w[0] acts first; w^ 1 = q t^L
            for k, l in enumerate(w):
                if l: v = [sum(a*x for a, x in zip(r, v)) % P for r in A]; q = q*pow(k + 1, -1, P) % P
                else: v = [a*x % P for a, x in zip(c, v)]
            bad[L] += (sum(x*y for x, y in zip(b, v)) - q*factorial(L)*pow(factorial(m + L + 1), -1, P)) % P != 0     # l_m(t^L) = L!/(m+L+1)!
    print(f'm={m} P={P}: tableau with c = A1, s = 10; failures by word length 0..8: {bad}'); assert not any(bad[:8]) and bad[8]
