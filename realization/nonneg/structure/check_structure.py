"""Exact tests, from the definitions, of the layer theorem, the node lemmas and the stage count of NOTES.md on examples:
classical methods of order <= 4, the 7-stage methods of order 5, and the recursive construction at orders 5 and 6 (and 7).
Run: python3 check_structure.py"""
import numpy as np, sympy as sp
from fractions import Fraction as Fr
from scipy.optimize import linprog
from order5_example import trees, gam, method, size
def phi(t, A):
    s = len(A); v = [Fr(1)]*s
    for x in t:
        w = phi(x, A); v = [v[i]*sum((A[i][j]*w[j] for j in range(i) if A[i][j]), Fr(0)) for i in range(s)]
    return v
TR = {n: trees(n) for n in range(1, 8)}
def analyze(A, b, p, name):
    A = [[Fr(str(x)) if not isinstance(x, Fr) else x for x in r] for r in A]; b = [Fr(str(x)) if not isinstance(x, Fr) else x for x in b]
    s = len(b); c = [sum(r) for r in A]; assert all(x >= 0 for r in A for x in r) and all(x >= 0 for x in b)
    P = {t: phi(t, A) for n in TR if n <= p for t in TR[n]}
    for t in P: assert sum(x*y for x, y in zip(b, P[t])) == Fr(1, gam(t)), (name, t)
    # order of stage j: largest m with Phi(t)_j = c^(|t|-1)*|t|/gam(t) for all |t| <= m+1 (only m <= p-1 is tested)
    order = []
    for j in range(s):
        m = 0
        while m+1 <= p-1 and all(P[t][j] == c[j]**(size(t)-1)*Fr(size(t), gam(t)) for t in TR[m+2]): m += 1
        order.append(m)
    dist = [None]*s
    for j in reversed(range(s)):
        if b[j] > 0: dist[j] = 0
        else:
            d = [dist[i]+1 for i in range(j+1, s) if A[i][j] > 0 and dist[i] is not None]; dist[j] = min(d) if d else None
    assert None not in dist
    assert all(order[j] >= (p-1-dist[j])//2 for j in range(s)), name            # Theorem 1
    for j in range(1, s):                                                        # Lemmas on nodes
        m = order[j]; nd = [c[i] for i in range(j) if A[j][i] > 0]
        if m >= 3:
            assert any(0 < y <= Fr(2, 3)*c[j] for y in nd)
            N = (m-1)//2; z = float(max(sp.Poly(sp.jacobi(N, 1, 0, sp.Symbol('x'))).nroots()))
            assert any((1+z)/2*float(c[j])-1e-12 <= y < c[j] for y in nd)
        n = (m+1)//2
        if n >= 2:
            g = [(1+float(r))/2*float(c[j]) for r in sorted(sp.Poly(sp.legendre(n, sp.Symbol('x'))).nroots())]
            assert all(any(u-1e-12 <= y <= v+1e-12 for y in nd) for u, v in zip(g, g[1:]))
    if p >= 7: assert s >= 2*p-4 and len({c[j] for j in range(1, s) if dist[j] == 0 or any(b[i]*A[i][j] > 0 for i in range(s))}) >= p-1
    print(name, 's=%d p=%d' % (s, p), 'orders(dist):', ' '.join('%d(%d)' % x for x in zip(order, dist)))
def posquad(nodes, x, d):
    """exact positive quadrature on [0,x], degree d, nodes given (Fractions); a vertex of the feasible set"""
    M = np.array([[float(y/x)**k for y in nodes] for k in range(d+1)]); r = np.array([1/(k+1) for k in range(d+1)])
    L = linprog(np.linspace(0, 1, len(nodes)), A_eq=M, b_eq=r, bounds=(0, None), method='highs-ds')
    if L.status != 0: return None
    S = [i for i in range(len(nodes)) if L.x[i] > 1e-11]
    Mx = sp.Matrix(d+1, len(S), lambda k, i: sp.Rational((nodes[S[i]]/x).numerator, (nodes[S[i]]/x).denominator)**k if k else 1)
    v = sp.symbols('v0:%d' % len(S)); sol = sp.linsolve((Mx, sp.Matrix([sp.Rational(1, k+1) for k in range(d+1)])), *v)
    assert sol; w = list(sol)[0]; assert not any(e.free_symbols for e in w) and all(e > 0 for e in w)
    return {S[i]: x*Fr(int(w[i].p), int(w[i].q)) for i in range(len(S))}
def recursive(p, H=240):
    """stages on grids k/H; order-q value at x by a positive formula of degree q-1 on values of order >= q-1; built on demand"""
    S = [(Fr(0), 99)]; rows = [{}]
    def need(x, q):
        for i, (y, o) in enumerate(S):
            if y == x and o >= q: return i
        if q == 1: r = {0: x}
        else:
            d = q-1; n = 3*q
            have = sorted({y for y, o in S if o >= q-1 and 0 < y < x})
            cand = [Fr(0)]+sorted(set(have) | {x*Fr(round(1000*np.sin(np.pi*k/(2*n))**2), 1000) for k in range(1, n)})
            Q = posquad(cand, x, d); assert Q is not None
            r = {need(cand[i], q-1) if i else 0: w for i, w in Q.items()}
        S.append((x, q)); rows.append(r); return len(S)-1
    cand = [Fr(0)]+[Fr(round(1000*np.sin(np.pi*k/(6*p))**2), 1000) for k in range(1, 3*p)]
    Q = posquad(cand, Fr(1), p-1); out = {need(cand[i], p-1) if i else 0: w for i, w in Q.items()}
    s = len(S); return [[rows[i].get(j, Fr(0)) for j in range(s)] for i in range(s)], [out.get(j, Fr(0)) for j in range(s)]
if __name__ == '__main__':
    h = Fr(1, 2)
    analyze([[0, 0], [1, 0]], [h, h], 2, 'Heun 2')
    analyze([[0]*3, [Fr(1, 3), 0, 0], [0, Fr(2, 3), 0]], [Fr(1, 4), 0, Fr(3, 4)], 3, 'Heun 3')
    analyze([[0]*4, [h, 0, 0, 0], [0, h, 0, 0], [0, 0, 1, 0]], [Fr(1, 6), Fr(1, 3), Fr(1, 3), Fr(1, 6)], 4, 'RK4')
    A, b = method(); analyze([[Fr(str(x)) for x in r] for r in A], [Fr(str(x)) for x in b], 5, 'order 5, Section 2')
    for p in (5, 6, 7): analyze(*recursive(p), p, 'recursive')
    # Butcher's 6-stage method of order 5: b, c >= 0, A with signs
    B = [[0]*6, [Fr(1,4)]+[0]*5, [Fr(1,8), Fr(1,8)]+[0]*4, [0, -h, 1, 0, 0, 0], [Fr(3,16), 0, 0, Fr(9,16), 0, 0], [Fr(-3,7), Fr(2,7), Fr(12,7), Fr(-12,7), Fr(8,7), 0]]
    bb = [Fr(x, 90) for x in (7, 0, 32, 12, 32, 7)]
    assert all(sum(x*y for x, y in zip(bb, phi(t, B))) == Fr(1, gam(t)) for n in range(1, 6) for t in TR[n]); print('Butcher (6 stages, order 5, b,c >= 0): order verified')
