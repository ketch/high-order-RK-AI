"""Test of qsys.py (g-form, with and without a tree family): substitute a stored method with its beta
(g = beta^(-1) computed here) into the equations; all must vanish to the precision of the method.
Usage: python3 test_qsys.py method_file s p [fam=name] [stab] [d1]"""
import sys, os, mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
from qsys import build
from famcount import fams
from trees import trees_of_order, coproduct, order
mp.mp.dps = 60

def parse_tree(s):
    # nested brackets, [] = one vertex
    pos = 0
    def rec():
        nonlocal pos
        assert s[pos] == '['; pos += 1
        ch = []
        while s[pos] == '[':
            ch.append(rec())
        assert s[pos] == ']'; pos += 1
        return tuple(sorted(ch))
    return rec()

fn, s, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); opts = sys.argv[4:]
fam = None
for o in opts:
    if o.startswith('fam='): fam = fams[o[4:]]
A = [[mp.mpf(0)] * s for _ in range(s)]; b = [mp.mpf(0)] * s; beta = {(): mp.mpf(0)}
for ln in open(fn):
    w = ln.split()
    if not w or w[0].startswith('#'): continue
    if w[0] == 'a': A[int(w[1]) - 1][int(w[2]) - 1] = mp.mpf(w[3])
    elif w[0] == 'b': b[int(w[1]) - 1] = mp.mpf(w[2])
    elif w[0] == 'beta': beta[parse_tree(w[1])] = mp.mpf(w[2])
T = [t for n in range(1, p) for t in trees_of_order(n)]
for t in T:
    beta.setdefault(t, mp.mpf(0))
g = {(): mp.mpf(0)}
for t in T:   # g = beta^(-1): sum over cuts g(forest) beta(trunk) = 0, beta(empty trunk) = 1
    acc = mp.mpf(0)
    for (f, tr), m in coproduct(t).items():
        if tr is None: continue
        v = mp.mpf(m)
        for u in f: v *= g[u]
        acc += v * beta[tr]
    g[t] = -acc
names, eqs, R, labels, info = build(s, p, d1='d1' in opts, stab='stab' in opts, fam=fam)
val = {}
c = [sum(A[i]) for i in range(s)]
for i in range(2, s + 1):
    if f"c{i}" in names: val[f"c{i}"] = c[i - 1]
for i in range(3, s + 1):
    for j in range(2, i): val[f"a{i}_{j}"] = A[i - 1][j - 1]
for i in range(1, s + 1): val[f"b{i}"] = b[i - 1]
for k, t in enumerate(info['gfree']): val[f"g{k}"] = g[t]
pt = [val[nm] for nm in names]
res = [mp.mpf(0)]*len(eqs)
for k, q in enumerate(eqs):
    acc = mp.mpf(0)
    for mon, cf in q.terms():
        v = mp.mpf(cf.numerator) / mp.mpf(cf.denominator)
        for x, e in zip(pt, mon):
            if e: v *= x**e
        acc += v
    res[k] = acc
worst = max(abs(r) for r in res)
if "-v" in opts:
    for lab, r in zip(labels, res): print(lab, mp.nstr(r, 3))
print(f"{len(eqs)} equations, max |residual| = {mp.nstr(worst, 5)}")
