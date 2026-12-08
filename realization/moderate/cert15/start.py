"""Starting point: the double-precision candidates of ../explicit/candidates/red3b_br0_1.jsonl, multipliers by least squares, Newton's method
on points of 1000 bits. python3 start.py line out.json   (the result is data for certify.py; nothing is proved here)"""
import json, sys
import numpy as np
from arith import *
from equations import *
def newton(v, it):
    for n in range(it):
        X = [D(x, [I(int(i == j) << P) for j in range(20)]) for i, x in enumerate(v)]; E, _ = equations(X); M = [list(e.g) + [-e.v] for e in E]
        M = [[I((x.lo + x.hi) // 2) for x in r] for r in M]
        for j in range(20):
            k = max(range(j, 20), key=lambda i: M[i][j].size()); M[j], M[k] = M[k], M[j]
            for i in range(20):
                if i != j: c = M[i][j] / M[j][j]; M[i] = [I((y.lo + y.hi) // 2) for y in (a - c * b for a, b in zip(M[i], M[j]))]
        st = [M[j][20] / M[j][j] for j in range(20)]; v = [I((x.lo + x.hi) // 2) for x in (a + b for a, b in zip(v, st))]
        print('step', n, 'residual %.2e' % max(abs(mid(e.v)) for e in E), 'largest change %.2e' % max(abs(mid(s)) for s in st))
    return v
if __name__ == '__main__':
    c = json.loads(open('../explicit/candidates/red3b_br0_1.jsonl').read().splitlines()[int(sys.argv[1]) - 1])['v']; d, w = c[0], c[1]; m = c[3:6]; x = [d * y for y in c[7:10]]
    f = [Q(y) for y in [d, w] + m + x]; E, (M1, M2, M3) = equations(f + [Q(0)] * 12); M1, M2, M3 = ([float(y) for y in M] for M in (M1, M2, M3)); R = range(1, 6)
    def ls(A, b): s = np.abs(A).max(0); return list(np.linalg.lstsq(A / s, b, rcond=None)[0] / s)
    l = ls(np.array([[M1[i + 1] / (i + 1), M1[i + 1], M1[i]] for i in R]), np.array([M2[i + 1] / (i + 1) for i in R])); k = ls(np.array([[M1[i + 1] / (i + 1), M1[i + 1], M1[i], M2[i]] for i in R]), np.array([M3[i + 1] / (i + 1) for i in R]))
    pi = [Q(1), Q(-1)]
    for y in f[2:5]: pi = pmul(pi, [1 - y, Q(-1)])
    C = np.array([[float(y) for y in moments(pmul(pi, [0] * j + [1]), 7)] for j in range(5)]).T; r = ls(C, np.array([1.] + [0] * 6))
    v = newton([I.of(Q(float(y))) for y in [d, w] + m + x + l + k + r], 14)
    json.dump(dict(bits=P, names=NAMES, center=[str(y.lo) for y in v]), open(sys.argv[2], 'x'), indent=0)
    for a, b in zip(NAMES, v): print(a, '%.15g' % mid(b))
