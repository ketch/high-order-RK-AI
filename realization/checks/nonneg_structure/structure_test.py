"""Theorem 1, Theorem 2 (k = 2), Lemmas A, B and the node counts in the proof of Theorem 7, tested from the definitions on methods of nonneg/construct
(read only; 60-digit values, defects below 1e-25 count as zero). Run: python3 structure_test.py"""
import os, math
from mpmath import mp, mpf
from gamma_paper import trees, size, dens
mp.dps = 60; TOL = mpf(10)**-25; D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../nonneg/construct/methods')
def val(t): return mpf(t.split('/')[0])/mpf(t.split('/')[1]) if '/' in t else mpf(t)
def load(fn):
    L = [l.split() for l in open(os.path.join(D, fn)) if l[0] in 'ab']; s = max(int(l[1]) for l in L); A = [[mpf(0)]*s for _ in range(s)]; b = [mpf(0)]*s
    for l in L:
        if l[0] == 'a': A[int(l[1])-1][int(l[2])-1] = val(l[3])
        else: b[int(l[1])-1] = val(l[2])
    return A, b
def test(fn, p):
    A, b = load(fn); s = len(b); nz = [[(j, a) for j, a in enumerate(r) if a != 0] for r in A]; assert all(a > 0 for r in nz for _, a in r) and min(b) >= 0
    memo = {}
    def phi(t):
        if t not in memo:
            v = [mpf(1)]*s
            for x in t: w = phi(x); v = [q*sum((a*w[j] for j, a in r), mpf(0)) for q, r in zip(v, nz)]
            memo[t] = v
        return memo[t]
    c = phi(((),)); assert all(abs(sum(x*y for x, y in zip(b, phi(t)))-mpf(1)/dens(t)) < TOL for n in range(1, p+1) for t in trees(n))
    order = []
    for j in range(s):
        m = 1
        while m < p-1 and all(abs(phi(t)[j]-c[j]**(m+1)*(m+2)/mpf(dens(t))) < TOL for t in trees(m+2)): m += 1
        order.append(m)
    U = [{j for j in range(1, s) if b[j] > 0}]
    while U[-1]: U.append({j for i in U[-1] for j, _ in nz[i] if j > 0})
    for l, u in enumerate(U):
        for j in u: assert order[j] >= min(p-1, (p-1-l)//2)                                  # Theorem 1 for every path length
    for j in range(1, s):
        if order[j] >= 3: assert any(0 < c[i] <= 2*c[j]/3+TOL for i, _ in nz[j])               # Lemma A
    key = lambda S: {mp.nstr(c[j], 20) for j in S}
    if all(order[j] >= 3 for j in U[0]): assert len(key(U[0] | U[1])) >= p-1                   # Lemma B
    S1 = {j for j in range(1, s) if order[j] == 1}; N2 = set(range(1, s))-S1
    z = [sum((a*c[j] for j, a in r), mpf(0))-x*x/2 for r, x in zip(nz, c)]
    if p-4 < len(U) and S1 & U[p-4]:                                                          # Theorem 2, k = 2, r = 0
        Z = {}; w = b
        for _ in range(p-4): w = [sum((w[i]*A[i][j] for i in range(s)), mpf(0)) for j in range(s)]
        for j in S1 & U[p-4]: Z[mp.nstr(c[j], 20)] = Z.get(mp.nstr(c[j], 20), 0)+w[j]*z[j]
        assert abs(sum(Z.values())) < TOL; nzv = [v for _, v in sorted(Z.items(), key=lambda q: mpf(q[0])) if abs(v) > TOL]
        assert not nzv or (len(nzv) >= 3 and sum(x*y < 0 for x, y in zip(nzv, nzv[1:])) >= 2)
    if p >= 7:
        V = set().union(*U[:p-5]); assert len(key(V)) >= 2*p-8 and not V & S1 and min(N2) not in V and s >= 2*p-4
    print('%-32s s=%d p=%d |S1|=%d |N2|=%d nodes in U0+U1: %d (p-1 = %d)' % (fn, s, p, len(S1), len(N2), len(key(U[0] | U[1])), p-1), flush=True)
for fn, p in (('s7_p5_rational.txt', 5), ('s7_p5_positive_rational.txt', 5), ('s10_p6_certified.txt', 6), ('s22_p6_chain_rational.txt', 6), ('s14_p7_certified.txt', 7), ('s38_p7_chain_rational.txt', 7), ('s20_p8_certified.txt', 8)): test(fn, p)
# Exact: the rational order-6 method with 22 stages has S1 = {2}. So |S1| >= 3 is not forced at order 6 (conjectured at the end of Section 3 of the notes).
from fractions import Fraction as F
from gamma_paper import order
L = [l.split() for l in open(os.path.join(D, 's22_p6_chain_rational.txt')) if l[0] in 'ab']; s = max(int(l[1]) for l in L); A = [[F(0)]*s for _ in range(s)]; b = [F(0)]*s
for l in L:
    if l[0] == 'a': A[int(l[1])-1][int(l[2])-1] = F(l[3])
    else: b[int(l[1])-1] = F(l[2])
c = [sum(r) for r in A]; S1 = [j+1 for j in range(1, s) if sum(a*x for a, x in zip(A[j], c)) != c[j]**2/2]; assert order(A, b, 7) == 6 and S1 == [2]; print('exact: order 6 with S1 =', S1)
