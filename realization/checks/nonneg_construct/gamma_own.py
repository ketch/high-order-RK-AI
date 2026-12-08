"""gamma(A,b) of Definition 1 in Fekete, Ketcheson, Loczi (2018), from the recursion (12) of that paper.
(12a) y_k^i = u_k + sum_j a_ij xi_k^j (y_{k-1}^j - y_k^j), (12b) the same with b; P_i = coefficient of u_{k-i} in the new u_k.
The polynomials are expanded by polynomial arithmetic in the independent variables xi^j_{k-l}, with exact rationals (no chains of stages).
A polynomial is a dict {frozenset of variables (j, l): coefficient}; a square of a variable would raise an error.
Lower bound: P = sum_n C_n xi^n - sum_m C_m xi^m. If every negative monomial m is split among positive monomials n = m / (one variable), with parts f(m,n) >= 0,
sum_n f(m,n) = C_m, then P >= sum_n xi^n (C_n - delta sum_m f(m,n)) on [0,delta]^N, which is >= 0 if delta <= C_n / sum_m f(m,n) for all n.
(a) equal parts; (b) parts from a linear program, rounded and then used exactly.
Upper bound: a vertex of [0,delta]^N with some P_i < 0, sign exact; and R(phi), the threshold factor of the stability function (their Proposition 1).
usage: python3 gamma_own.py file [file ...]"""
import sys, random, numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from order5_check import load
def polys(A, b):
    s = len(b); rows = A + [b]; memo = {}
    def add(p, q, f, var):
        for m, v in q.items():
            if var is not None:
                if var in m: raise ValueError('not multilinear')
                m = m | {var}
            w = p.get(m, 0) + f*v
            if w: p[m] = w
            else: p.pop(m, None)
    def Y(i, l):
        """value i (0-based; i = s: the new solution) in cell k-l: dict cell -> polynomial"""
        if (i, l) not in memo:
            out = {l: {frozenset(): F(1)}}
            for j in range(min(i, s)):
                if rows[i][j]:
                    for nb, sg in ((l+1, 1), (l, -1)):
                        for cell, q in Y(j, nb).items(): add(out.setdefault(cell, {}), q, sg*rows[i][j], (j+1, l))
            memo[i, l] = out
        return memo[i, l]
    return Y
def lower(P, mode):
    """exact lower bound for the largest cube on which all polynomials in the list P are >= 0; 0 if a negative monomial has no divisor"""
    worst = None; arg = None
    for k, Q in P.items():
        neg = [m for m in Q if Q[m] < 0]; pos = [n for n in Q if Q[n] > 0]; ix = {n: a for a, n in enumerate(pos)}
        if not neg: continue
        E = [(a, ix[m - {v}]) for a, m in enumerate(neg) for v in sorted(m) if m - {v} in ix]
        if {a for a, _ in E} != set(range(len(neg))): return F(0), (k, sorted(neg[min(set(range(len(neg))) - {a for a, _ in E})]))
        deg = [0]*len(neg)
        for a, _ in E: deg[a] += 1
        if mode == 'equal': part = [F(1, deg[a]) for a, _ in E]
        else:       # minimize t: sum_m C_m part(m,n) <= t C_n
            n = len(E); r = [c for _, c in E] + list(range(len(pos))); c = list(range(n)) + [n]*len(pos)
            v = [float(-Q[neg[a]]/Q[pos[c_]]) for a, c_ in E] + [-1.0]*len(pos)
            R = linprog(np.r_[np.zeros(n), 1], A_ub=coo_matrix((v, (r, c))), b_ub=np.zeros(len(pos)), A_eq=coo_matrix((np.ones(n), ([a for a, _ in E], range(n))), shape=(len(neg), n+1)), b_eq=np.ones(len(neg)), bounds=(0, None), method='highs'); assert R.status == 0
            x = [F(round(max(z, 0)*10**9), 10**9) for z in R.x[:n]]; tot = [F(0)]*len(neg)
            for (a, _), z in zip(E, x): tot[a] += z
            part = [z/tot[a] for (a, _), z in zip(E, x)]
        chk = [F(0)]*len(neg); load_ = [F(0)]*len(pos)
        for (a, c_), z in zip(E, part): chk[a] += z; load_[c_] += -Q[neg[a]]*z; assert z >= 0
        assert all(z == 1 for z in chk)
        d = min(Q[pos[c_]]/load_[c_] for c_ in range(len(pos)) if load_[c_]); 
        if worst is None or d < worst: worst, arg = d, k
    return worst, arg
def vertex(P, deltas, rng, reps=40):
    best = None
    for d in deltas:
        hit = None
        for k, Q in P.items():
            vs = sorted({v for m in Q for v in m}); iv = {v: a for a, v in enumerate(vs)}
            if not vs: continue
            M = np.zeros((len(Q), len(vs)), bool); C = np.array([float(v)*float(d)**len(m) for m, v in Q.items()])
            for a, m in enumerate(Q): M[a, [iv[v] for v in m]] = True
            for _ in range(reps):
                off = np.array([rng.random() < .5 for _ in vs]); miss = (M & off).sum(1); f = C[miss == 0].sum()
                while True:
                    g = [C[(miss + (M[:, j] if not off[j] else -M[:, j].astype(int))) == 0].sum() for j in range(len(vs))]; j = int(np.argmin(g))
                    if g[j] >= f - 1e-15: break
                    miss = miss + (M[:, j] if not off[j] else -M[:, j].astype(int)); off[j] = not off[j]; f = g[j]
                if f < -1e-12:
                    on = {v for v in vs if not off[iv[v]]}; e = sum(v*d**len(m) for m, v in Q.items() if m <= on)
                    if e < 0: hit = (k, sorted(on), float(e)); break
            if hit: break
        if hit is None: break
        best = (d, hit)
    return best
def threshold(A, b):
    """R(phi): largest r such that phi and all derivatives are >= 0 on [-r, 0]; equivalently phi(z) = sum_j g_j (1+z/r)^j with g_j >= 0"""
    from math import comb
    s = len(b); co = [F(1)]; v = [F(1)]*s
    for _ in range(s): co.append(sum(x*y for x, y in zip(b, v))); v = [sum(a*x for a, x in zip(r, v)) for r in A]
    def ok(r): return all(sum(co[i]*r**i*comb(i, j)*(-1)**(i-j) for i in range(j, s+1)) >= 0 for j in range(s+1))
    lo, hi = F(0), F(8)
    for _ in range(40):
        mid = (lo+hi)/2
        if ok(mid): lo = mid
        else: hi = mid
    return float(lo)
if __name__ == "__main__":
    for fn in sys.argv[1:]:
        A, b = load(fn) if fn != 'RK4' else ([[F(0)]*4, [F(1, 2), F(0), F(0), F(0)], [F(0), F(1, 2), F(0), F(0)], [F(0), F(0), F(1), F(0)]], [F(1, 6), F(1, 3), F(1, 3), F(1, 6)])
        s = len(b); Y = polys(A, b); P = Y(s, 0); V = {v for Q in P.values() for m in Q for v in m}
        print(fn.split('/')[-1], ': polynomials P_0..P_%d' % max(P), 'monomials', sum(map(len, P.values())), 'variables', len(V), 'of', s*(s+1)//2)
        assert set(P) <= set(range(s+1)) and all(j + l <= s for j, l in V)
        tot = {}
        for Q in P.values():
            for m, v in Q.items(): tot[m] = tot.get(m, 0) + v
        assert {m: v for m, v in tot.items() if v} == {frozenset(): 1}
        d1, w1 = lower(P, 'equal'); print('  lower bound, equal parts:', d1, float(d1), w1)
        if d1:
            d2, w2 = lower(P, 'lp'); print('  lower bound, parts from a linear program:', float(d2), '(polynomial', w2, '); >= 0.2:', d2 >= F(1, 5))
            S = {(i+1, k): Q for i in range(1, s) for k, Q in Y(i, 0).items()}; e1, _ = lower(S, 'equal'); e2, w = lower(S, 'lp'); print('  the same for the polynomials of all stages: equal parts', float(e1), 'linear program', float(e2), w)
            up = vertex(P, [F(j, 1000) for j in range(1000, 100, -20)], random.Random(5), 12)
            if up: print('  upper bound:', up[0], 'polynomial', up[1][0], 'value', up[1][2], 'variables (stage, l) equal to delta:', up[1][1])
        print('  threshold factor R(phi):', threshold(A, b))
