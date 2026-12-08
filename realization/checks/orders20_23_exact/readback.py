"""[N] Reads a tableau from a text file and tests all rooted trees by spans; then the same with one coefficient changed by 1e-20. usage: readback.py FILE ORDER LOG2TOL"""
import sys
from ballc import *
A, b = {}, {}
for l in open(sys.argv[1]):
    w = l.split()
    if w and w[0] == 'a': A[int(w[1])-1, int(w[2])-1] = R(w[-1])
    if w and w[0] == 'b': b[int(w[1])-1] = R(w[-1])
n = max(i for i, j in A)+1; b = [b.get(i, R(0)) for i in range(n)]; p = int(sys.argv[2]); tol = int(sys.argv[3]); T = [[A.get((i, j), R(0)) for j in range(i)] for i in range(n)]; print('%s: %d stages' % (sys.argv[1].split('/')[-1], n))
for nm, M in (('as stored', T), ('one coefficient (row %d, column %d) + 1e-20' % (n-5, 7), [[x+R('1e-20') if (i, j) == (n-6, 6) else x for j, x in enumerate(r)] for i, r in enumerate(T)])):
    L = []; D = trees(M, b, p, tol, log=lambda s, **k: L.append(s)); print('   %s: largest defect through order %d: %s; at order %d: %s; first order with a defect above 1e-30: %s' % (nm, p, small(biggest(D[:p])), p+1, small(D[p]), next((i+1 for i, x in enumerate(D) if x > R('1e-30')), None))); print('     gap of the rank decisions, worst order:', L[p-1].split('gap')[1])
