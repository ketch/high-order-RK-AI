"""Exact interpolation in w of the grid data (det and adjugate entries, already interpolated in Y).

Nodes w0 = 2..177 (176 nodes, degree bound 175 proved by the row degrees of M); nodes 178, 179 check.
Integer polynomials are recovered by Newton forward differences (exact; the k-th difference of an integer
polynomial at consecutive integers is divisible by k!) and Horner in the falling-factorial basis.
Output (pickle): {'det': [w-coeff list for Y^k, k = 0..70], 'adj': {(col, entry): [w-coeff list for Y^k, k=0..69]},
'adjcols': ..., 'need': ...}
"""
import json, sys, glob, pickle
from math import factorial
import flint

files = sorted(glob.glob(sys.argv[1] + '_*.jsonl'))
recs = {}
meta = None
for fn in files:
    for line in open(fn):
        r = json.loads(line)
        recs[r['w']] = r
        meta = (r['adjcols'], r['need'])
nodes = list(range(2, 178))
checks = [178, 179]
assert all(w in recs for w in nodes + checks), 'missing nodes'
x0 = nodes[0]
n = len(nodes)
FACT = [factorial(k) for k in range(n)]
X = flint.fmpz_poly([0, 1])


def interp(vals):
    a = list(vals)
    coef = [a[0]]
    for k in range(1, n):
        a = [a[i + 1] - a[i] for i in range(len(a) - 1)]
        q, r = divmod(a[0], FACT[k])
        assert r == 0
        coef.append(q)
    p = flint.fmpz_poly([coef[-1]])
    for k in range(n - 2, -1, -1):
        p = p * (X - (x0 + k)) + coef[k]
    return p


def build(getter, nY):
    out = []
    for k in range(nY):
        p = interp([getter(recs[w], k) for w in nodes])
        for wc in checks:
            assert p(wc) == getter(recs[wc], k), 'check node failed'
        out.append([int(c) for c in p.coeffs()])
    return out


res = {'adjcols': meta[0], 'need': meta[1]}
res['det'] = build(lambda r, k: int(r['det'][k]), 71)
print('det done; w-degrees', [len(c) - 1 for c in res['det']][:5], '...', flush=True)
res['adj'] = {}
nent = len(recs[2]['adj'])
for e in range(nent):
    res['adj'][e] = build(lambda r, k: int(r['adj'][e][k]), 70)
    if e % 10 == 0:
        print('adj entry', e, 'done', flush=True)
pickle.dump(res, open(sys.argv[2], 'wb'))
print('written', sys.argv[2])
