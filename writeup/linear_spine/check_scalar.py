# For scalar y'=m(t)y: the coefficient of h^q m_{k1}...m_{kr} y0 /(k1!...kr!) in the local error is
# sum over sequences (k1..kr) [r + sum k = q, all k_i>=0] with the same multiset of (weight - exact) of the word
# b^T C^{k1} A ... A C^{kr} e. Map each sequence to its caterpillar (canonical: trailing k_r=0 -> merge into k_{r-1}+1).
# Rank of the resulting rows over the caterpillars of order q = number of independent scalar conditions at order q.
import itertools, sympy as sp
from collections import defaultdict
def seqs(q):
    """compositions of q into positive parts k_i+1"""
    if q == 0:
        yield (); return
    for first in range(1, q+1):
        for rest in seqs(q-first):
            yield (first-1,) + rest
def canon(ks):
    ks=list(ks)
    while len(ks)>1 and ks[-1]==0:
        ks.pop(); ks[-1]+=1
    return tuple(ks)
tot_s=tot_c=0
for q in range(1, 11):
    cats=sorted({canon(k) for k in seqs(q)})
    idx={c:i for i,c in enumerate(cats)}
    rows=defaultdict(lambda:[0]*len(cats))
    for ks in seqs(q):
        rows[tuple(sorted(ks))][idx[canon(ks)]]+=1
    rk=sp.Matrix(list(rows.values())).rank()
    tot_s+=rk; tot_c+=len(cats)
    print(f"order {q}: caterpillars {len(cats)}, scalar conditions {rk}; through order {q}: {tot_c} vs {tot_s}")
