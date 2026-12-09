"""words_own.py FILE STAGES ORDER: all order conditions of linear problems y' = M(t)y for a DIRK tableau, supervisor's own program.
b w 1 = product of 1/(number of letters from this one to the right, plus 1) over the letters A of w, for w = word in A and C = diag(c), length <= ORDER-1; c = A 1.
Each word is split as w = u v with |v| = min(|w|, H); rows b u and columns v 1 are stored as integers (fixed point), and all products are formed.
The exact value of b w 1: apply v to the polynomial 1 (C: multiply by t, A: integrate from 0), then integrate over [0,1]."""
import sys
from fractions import Fraction
DIG = 150; S = 10**DIG
f, n, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
def fix(s):
    x = Fraction(s); return (x.numerator*S)//x.denominator
A = [[0]*n for _ in range(n)]; b = [0]*n
for l in open(f):
    v = l.split()
    if not v or v[0].startswith('#'): continue
    if v[0] == 'a': A[int(v[1])-1][int(v[2])-1] = fix(v[3])
    elif v[0] == 'b': b[int(v[1])-1] = fix(v[2])
    else: raise SystemExit('unknown line: ' + l[:60])
assert all(A[i][j] == 0 for i in range(n) for j in range(i+1, n)), 'not lower triangular'
c = [sum(r) for r in A]
L, H = p-1, p//2
def col(v): return [sum(A[i][j]*v[j] for j in range(i+1))//S for i in range(n)], [c[i]*v[i]//S for i in range(n)]
def row(r): return [sum(r[i]*A[i][j] for i in range(j, n))//S for j in range(n)], [r[i]*c[i]//S for i in range(n)]
# every word applied to 1 gives const*t^deg: the constant is enough, the degree is the length
cols = {0: [([S]*n, Fraction(1))]}
for k in range(1, H+1):
    cols[k] = []
    for v, q in cols[k-1]:
        a, d = col(v); cols[k] += [(a, q/k), (d, q)]
rows = {0: [(b, [])]}          # letters of u from right to left are needed for the exact value; store u as a string, leftmost letter first
for k in range(1, L+2-H):
    rows[k] = []
    for r, u in rows[k-1]:
        a, d = row(r); rows[k] += [(a, u+['A']), (d, u+['C'])]
def value(u, deg, q):
    for x in reversed(u):
        deg += 1
        if x == 'A': q = q/deg
    return q/(deg+1)
for length in range(0, L+2):
    k = min(length, H); worst = Fraction(0); least = None; cnt = 0
    for r, u in rows[length-k]:
        # the value is q times a constant that depends only on u
        g = value(u, k, Fraction(1)); gi = (g.numerator*S)//g.denominator
        for v, q in cols[k]:
            e = Fraction(sum(x*y for x, y in zip(r, v))//S - gi*q.numerator//q.denominator, S)
            rel = abs(e/(g*q)); cnt += 1
            worst = max(worst, rel); least = rel if least is None else min(least, rel)
    print('words of length %2d (order %2d): %6d, largest relative error %.1e, smallest %.1e' % (length, length+1, cnt, float(worst), float(least)), flush=True)
print('implicit stages:', sum(1 for i in range(n) if A[i][i] != 0), ' max|a| %.1e max|b| %.1e' % (max(abs(x) for r in A for x in r)/S, max(map(abs, b))/S))
