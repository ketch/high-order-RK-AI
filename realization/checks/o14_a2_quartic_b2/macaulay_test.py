"""Is 1 in the degree-<=D affine Macaulay row space of the eleven generators modulo p?
(i.e. does a certificate 1 = sum c_i F_i with deg(c_i F_i) <= D exist mod p?)
Usage: macaulay_test.py p D"""
import sys, itertools
from flint import nmod_mat
p, D = int(sys.argv[1]), int(sys.argv[2])
gfile = sys.argv[3] if len(sys.argv) > 3 else 'gens11.txt'
names = ['q2', 'q3', 'q4', 'r2', 'r3', 'r4', 'w', 'G', 'H', 'u'] if gfile == 'gens11.txt' else ['q2', 'q3', 'q4', 'r2', 'r3', 'r4', 'G', 'H', 'u']
nv = len(names)
import sympy as sp
syms = sp.symbols(names)
gens = [sp.Poly(sp.sympify(l.strip(), locals=dict(zip(names, syms))), *syms) for l in open(gfile) if l.strip()]
def monos(deg):
    out = []
    for d in range(deg + 1):
        for c in itertools.combinations_with_replacement(range(nv), d):
            e = [0] * nv
            for i in c: e[i] += 1
            out.append(tuple(e))
    return out
cols = monos(D); cidx = {m: i for i, m in enumerate(cols)}
rows = []
for P in gens:
    dP = P.total_degree(); terms = [(m, int(c) % p) for m, c in P.terms()]
    for m in monos(D - dP):
        rows.append({cidx[tuple(a + b for a, b in zip(m, t))]: c for t, c in terms})
print('D', D, 'rows', len(rows), 'cols', len(cols), flush=True)
M = nmod_mat(len(rows), len(cols), p)
for i, r in enumerate(rows):
    for j, c in r.items(): M[i, j] = c
r0 = M.rank()
e = nmod_mat(1, len(cols), p); e[0, cidx[tuple([0] * nv)]] = 1
M2 = nmod_mat(len(rows) + 1, len(cols), p)
for i, r in enumerate(rows):
    for j, c in r.items(): M2[i, j] = c
M2[len(rows), cidx[tuple([0] * nv)]] = 1
r1 = M2.rank()
print('rank', r0, 'rank with target 1', r1, '-> 1 in row space' if r0 == r1 else '-> 1 NOT in row space', flush=True)
