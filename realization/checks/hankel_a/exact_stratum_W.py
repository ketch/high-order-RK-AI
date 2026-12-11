"""W(gamma_beta) at one exact rational point of the stratum S_n (D(1..n) relations on beta through order p-1),
over Q (no prime).  Usage: python3 exact_stratum_W.py <p> <n> [seed].  Checker A, 2026-12-11."""
import sys, os, random
from fractions import Fraction as F
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'effective_order', 'hankel'))
import catlib as L
from profiles import sn_relations
from tri_bound import window_bound
from check_hankel import rank_q
p, n = int(sys.argv[1]), int(sys.argv[2])
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
rng = random.Random(seed)
unk = [t for m in range(2, p) for t in L.cats_of_order(m)]
idx = {t: i for i, t in enumerate(unk)}
rows = []
for rel in sn_relations(p, n):
    row = [0] * len(unk)
    for t, c in rel.items():
        if t in idx:
            row[idx[t]] += c
    rows.append(row)
ns = sp.Matrix(rows).nullspace()
print('p=%d S_%d: %d unknowns, %d relations, nullspace dim %d (over Q)' % (p, n, len(unk), len(rows), len(ns)), flush=True)
coef = [rng.randint(-5, 5) or 1 for _ in ns]
beta = {t: F(0) for t in L.all_cats(p)}
for i, t in enumerate(unk):
    beta[t] = F(str(sum(c * v[i] for c, v in zip(coef, ns))))
# check the relations
for rel in sn_relations(p, n):
    assert sum(c * beta[t] for t, c in rel.items()) == 0
g = L.conjugate(beta, p)
W, arg = window_bound(g, p, rank_q)
print('p=%d S_%d exact rational point: W = %d at %s' % (p, n, W, arg))
print('nonzero beta values:', sum(1 for v in beta.values() if v != 0))
prof = L.profile(g, p, rank_q)
print(L.fmt_profile(prof, p))
