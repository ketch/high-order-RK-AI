"""Trees, reduced equations and derivatives, written for this check (nothing imported from nonneg/construct).

A tree is a tuple of its children, in a canonical order. An 'equation' is (kind, tree), kind = 0 for the output or i >= 2 for stage i:
  kind 0: gamma(t) b.Phi_t - 1;   kind i: gamma(t) (A Phi_t)_i - c_i^|t|.
Everything is evaluated in integers; a number v stands for v / 10^(D * degree)."""
import re, json
from functools import lru_cache
D = 80; N = 10 ** D

@lru_cache(None)
def forests(n, top):
    """multisets of trees with n vertices in total, each with index <= top in ALL"""
    if n == 0: return [()]
    out = []
    for k in range(min(top, len(ALL) - 1), -1, -1):
        t = ALL[k]
        if size(t) <= n: out += [(t,) + r for r in forests(n - size(t), k)]
    return out
@lru_cache(None)
def size(t): return 1 + sum(map(size, t))
@lru_cache(None)
def dens(t):
    g = size(t)
    for u in t: g *= dens(u)
    return g
ALL = []; BY = {}
def build(p):
    while len(BY) < p:
        n = len(BY) + 1; new = forests(n - 1, len(ALL) - 1) if n > 1 else [()]
        BY[n] = list(new); ALL.extend(new); forests.cache_clear()
    return BY
build(9)
assert [len(BY[n]) for n in range(1, 10)] == [1, 1, 2, 4, 9, 20, 48, 115, 286]
# independent test of the densities: the sum over all trees of n vertices of n!/(gamma(t) sigma(t)) is (n-1)! (number of increasing trees)
from math import factorial
from collections import Counter
from fractions import Fraction as Fr
def sym(t):
    r = 1
    for u, m in Counter(t).items(): r *= factorial(m) * sym(u) ** m
    return r
for n in range(1, 10): assert sum(Fr(factorial(n), dens(t) * sym(t)) for t in BY[n]) == factorial(n - 1)

def read(fn):
    """file -> s, layers, set of entries declared free, dict entry -> integer (value * 10^80); entries ('a',i,j), ('b',i), 1-based"""
    x = {}; H = []
    for l in open(fn):
        if l[0] == '#': H.append(l); continue
        w = l.split()
        if not w: continue
        key = ('a', int(w[1]), int(w[2])) if w[0] == 'a' else ('b', int(w[1])); v = Fr(w[-1]) * N
        assert v.denominator == 1 and v > 0 and key not in x; x[key] = int(v)
    L = [int(v) for v in re.search(r'\((.*)\)', H[1]).group(1).split(',')]; s = len(L) + 1
    free = set()
    for w in H[3][1:].split():
        free.add(('a',) + tuple(map(int, w[1:].split(','))) if w[0] == 'a' else ('b', int(w[1:])))
    assert free <= set(x)
    return s, dict(zip(range(2, s + 1), L)), free, x

def reduced_equations(s, p, L, q):
    """(S) and (T) of the notes. M(l) = min q_i over L_i <= l."""
    M = lambda l: min(q[i] for i in L if L[i] <= l)
    def irreducible(t, l0):
        return all(not 2 <= size(u) <= M(l0) and irreducible(u, l0 + 1) for u in t)
    E = [(0, t) for n in range(1, p + 1) for t in BY[n] if irreducible(t, 0)]; nT = len(E)
    for i in range(2, s + 1): E += [(i, t) for n in range(2, q[i] + 1) for t in BY[n] if irreducible(t, L[i] + 1)]
    return E, nT
def check_pattern(s, L, x):
    for k in x:
        if k[0] == 'b': assert k[1] == 1 or L[k[1]] == 0, k
        else:
            _, i, j = k; assert 1 <= j < i <= s and (j == 1 or L[j] <= L[i] + 1), k

class Point:
    """integer evaluation at one point x >= 0 (dict of scaled integers)"""
    def __init__(S, s, x, scale=N):
        S.s, S.N = s, scale; S.row = [[] for _ in range(s)]; S.b = [0] * s
        for k, v in x.items():
            if k[0] == 'a': S.row[k[1]-1].append((k[2]-1, v))
            else: S.b[k[1]-1] = v
        S.c = [sum(v for _, v in r) for r in S.row]; S.mP = {(): [1] * s}; S.mU = {}
    def U(S, t):
        if t not in S.mU:
            f = S.Phi(t); S.mU[t] = [sum(v * f[j] for j, v in r) for r in S.row]
        return S.mU[t]
    def Phi(S, t):
        if t not in S.mP:
            f = S.Phi(t[1:]); g = S.U(t[0]); S.mP[t] = [a * b for a, b in zip(f, g)]
        return S.mP[t]
    def fg(S, e):
        """the two parts f, g (polynomials with nonnegative coefficients) of the equation f - g, scaled by N^|t|"""
        i, t = e; n = size(t)
        if i == 0: return dens(t) * sum(a * b for a, b in zip(S.b, S.Phi(t))), S.N ** n
        return dens(t) * S.U(t)[i-1], S.c[i-1] ** n
    def dfg(S, e, var):
        """derivatives of f and g by one backward pass through the tree, scaled by N^(|t|-1)"""
        i, t = e; s = S.s; G = {}
        def down(w, t):     # w: row vector with which Phi_t is multiplied
            for k, u in enumerate(t):
                if k and t[k-1] == u: continue
                mult = t.count(u); r = [a * b * mult for a, b in zip(w, S.Phi(t[:k] + t[k+1:]))]; edge(r, u)
        def edge(r, u):     # term r A Phi_u
            f = S.Phi(u); w = [0] * s
            for a in range(s):
                if r[a]:
                    for j in range(a): G['a', a+1, j+1] = G.get(('a', a+1, j+1), 0) + r[a] * f[j]
                    for j, v in S.row[a]: w[j] += r[a] * v
            down(w, u)
        if i == 0:
            for j, v in enumerate(S.Phi(t)): G['b', j+1] = v
            down(S.b, t); dg = {}
        else:
            edge([int(a == i - 1) for a in range(s)], t); n = size(t)
            dg = {('a', i, j): n * S.c[i-1] ** (n - 1) for j in range(1, i)}
        d = dens(t)
        return [d * G.get(v, 0) for v in var], [dg.get(v, 0) for v in var]
