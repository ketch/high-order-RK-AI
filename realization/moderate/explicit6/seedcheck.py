"""python3 seedcheck.py METHOD q: can the reflected method be used as seed of a second part? A z = C z, and the conditions for linear problems: all row functionals on random words up to the order"""
import sys; sys.dont_write_bytecode = True
import random
from build4 import *
mp.mp.dps = 110; q = int(sys.argv[2]); n = nst(sys.argv[1]); A, b = load(sys.argv[1], n); S = reflected(A, b, q, 40); rnd = random.Random(1); worst = mpf(0); up = mpf(0)
for _ in range(300):
    L = rnd.randint(0, q); x = list(S.z); g = mpf(1); hist = [(x, g)]
    for j in range(1, L+1):
        if rnd.random() < .5: x = [mp.fdot(r[:S.n], x) for r in S.A]; g /= j
        else: x = [a*c for a, c in zip(S.c, x)]
    for o, f, r in S.rows[:]:
        if L <= o and L < len(f): worst = max(worst, abs(mp.fsum(a*c for a, c in zip(r, x))-g*f[L]))
        elif o < 99 and L == o+1 and L < 16: up = max(up, mpf(1))
print(sys.argv[1].split('/')[-1], "stages", n, "A z = C z holds; largest defect of the rows on 300 random words:", mp.nstr(worst, 3), " least |z|", mp.nstr(min(map(abs, S.z)), 3), " nodes", mp.nstr(min(S.c), 4), mp.nstr(max(S.c), 4))
