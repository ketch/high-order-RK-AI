"""Extrapolation and Picard (spectral deferred correction) methods of orders 10 to 16, exactly over prime fields.
Run: python3 test_exact.py"""
import random, sys, time
from core import *; from methods import *
rng = random.Random(1); t0 = time.time()
P = 33554393; assert isprime(P)
for p in range(10, 17):
    K = Mod(P); analyze(K, *extrapolation(P, p), p, 'Euler extrapolation 1..p', f12=p <= 13)
for p in (10, 11, 12):
    K = Mod(P); analyze(K, *extrapolation(P, p, [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64][:p] if p < 12 else [1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 16, 20]), p, 'Euler extrapolation, shared nodes', f12=p < 12)
for kind, s in (('lobatto', 5), ('lobatto', 6), ('lobatto', 7), ('radau', 5), ('radau', 6)):
    P, r = quad_nodes(kind, s, rng); p = 2*s+(kind == 'radau'); K = Mod(P)
    rr = r[::-1]
    nested = [rr[:l] for l in range(1, s)]+[r]*(p-s)          # nodes of the early blocks taken from the final ones
    generic = [rng.sample(range(2, P), l) for l in range(1, s)]+[r]*(p-s)
    same = [[1]+rng.sample(range(2, P), l-1) for l in range(1, s)]+[r]*(p-s)
    for nm, bl in (('nested', nested), ('generic', generic), ('node 1 in each block', same)):
        analyze(K, *picard(P, bl), p, f'Picard {kind} {nm}')
print('all assertions passed, %.0f s' % (time.time()-t0))
