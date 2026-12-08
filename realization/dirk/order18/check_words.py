"""check_words.py FILE STAGES ORDER [RANDOM=300] : linear problems, from the file alone. b w(A,C) 1 = integral of w(J,t) 1 for random words of every length <= ORDER-1 (exact right sides), 120 digits."""
import sys, random
from fractions import Fraction as Fr
from mpmath import mp, mpf
mp.dps = 120; f, n, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); R = int(sys.argv[4]) if len(sys.argv) > 4 else 300
A = [[] for _ in range(n)]; b = [mpf(0)]*n
for l in open(f):
    w = l.split()
    if w and w[0] == 'a':
        i, j, x = int(w[1])-1, int(w[2])-1, mpf(w[3]); assert j <= i
        if x != 0: A[i].append((j, x))
    elif w and w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
c = [sum((x for _, x in r), mpf(0)) for r in A]; rng = random.Random(1)
for L in range(0, p+1):
    worst = mpf(0); N = min(2**L, R); words = range(2**L) if 2**L <= R else [rng.getrandbits(L) for _ in range(N)]
    for w in words:
        v = [mpf(1)]*n; k = 0; g = Fr(1)                       # the polynomial of a word is g t^k
        for i in range(L):
            if w >> i & 1: v = [sum((x*v[j] for j, x in r), mpf(0)) for r in A]; k += 1; g /= k
            else: v = [x*y for x, y in zip(c, v)]; k += 1
        ex = g/(k+1); worst = max(worst, abs(sum(x*y for x, y in zip(b, v))*ex.denominator/ex.numerator-1))
    print('length', L, 'words', N, 'largest relative error', mp.nstr(worst, 2), flush=True)
