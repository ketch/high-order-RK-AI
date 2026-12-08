"""Section 5 (growth p^3 log p): numerical tests of each step, independent code. Run: python3 large_p.py"""
import math, numpy as np
from scipy.special import roots_legendre, roots_jacobi
from scipy.optimize import linprog
def feasible(t, d, x=1.):
    """is there a nonnegative formula on the nodes t, exact on [0,x] for degree d? Least l1 norm of the defect in the Legendre basis"""
    s = 2*np.asarray(t)/x-1; V = np.polynomial.legendre.legvander(s, d).T; V = V/np.maximum(1, np.abs(V).max(0)); r = np.zeros(d+1); r[0] = 1.; I = np.eye(d+1)
    L = linprog(np.concatenate([np.zeros(len(s)), np.ones(2*d+2)]), A_eq=np.hstack([V, I, -I]), b_eq=r, bounds=(0, None), method='highs'); assert L.status == 0, L.message
    assert L.fun < 1e-9 or L.fun > 1e-6, L.fun; return L.fun < 1e-9
# Lemma E: no positive formula of degree 2n-2 avoids [xi_k, xi_{k+1}] or [1-eps, 1) (nodes > 1 allowed); slightly smaller gaps are possible
grid = np.unique(np.concatenate([np.linspace(0, 1, 1501), np.linspace(1, 3, 200)]))
for n in range(2, 8):
    xi = (1+roots_legendre(n)[0])/2; z = (1+roots_jacobi(n-1, 1, 0)[0].max())/2; assert z >= xi[-2]
    for k in range(n-1):
        lo, hi = xi[k], xi[k+1]; m = .01*(hi-lo); assert not feasible(grid[(grid < lo-m) | (grid > hi+m)], 2*n-2), (n, k)
        assert feasible(np.concatenate([grid[(grid < lo+m) | (grid > hi-m)], xi]), 2*n-2)
    assert not feasible(grid[(grid < z-.01*(1-z)) | (grid >= 1)], 2*n-2); assert feasible(np.concatenate([grid[(grid < z+.01*(1-z)) | (grid >= 1)], [z]]), 2*n-2)
print('Lemma E: intervals confirmed and sharp (within 1 percent of their length), n = 2..7')
# The counts of the lower bound with the true zeros
for V in list(range(37, 400, 2))+[801, 2001]:
    n = (V-1)//2; psi = math.pi/V; xi = np.concatenate([[np.nan], (1+roots_legendre(n)[0])/2]); k = np.arange(1, n+1)
    assert np.all(xi[1:] > np.sin((k-.5)*psi)**2) and np.all(xi[1:] < np.sin(k*psi)**2)
    eps = 1-(1+roots_jacobi(n-1, 1, 0)[0].max())/2; assert eps <= math.sin(2*psi)**2
    I = [i for i in range(0, 60, 2) if 2.**(-i-1) >= 4*psi]; assert len(I) >= .5*math.log2(V/(8*math.pi))
    for i in I: assert any(xi[k] >= 4.**(-i-1) and xi[k+1] <= 4.**(-i) for k in range(1, n)); assert 4.**(-i-2) >= xi[2]
    a = [a for a in range(1, n) if (3*a-2)*psi >= math.pi/6-1e-14 and (3*a+1)*psi <= math.pi/3+1e-14]; assert len(a) >= V/18-2; T = V//8
    for j, q in enumerate(a):
        low = xi[3*q]*(1-eps)**T; assert low > (xi[3*a[j-1]+1] if j else .25) and xi[3*q+1] < .75       # chain stays above the previous window
print('lower bound: zeros, scales, windows, chains verified with the true zeros for 37 <= V < 400, V = 801, 2001')
def bound(p):
    B = [(math.floor(p+3-17*V/8)*V*(V-36)/144*.5*math.log2(V/(8*math.pi)), V) for V in range(37, p, 2) if p+3-17*V/8 >= 1]; return max(B, default=(0, 0))
def sharper(p):      # same proof with integer counts
    best = 0
    for V in range(37, p, 2):
        R = p+3-2*V-V//8; psi = math.pi/V
        if R < 1: continue
        ni = sum(2.**(-i-1) >= 4*psi for i in range(0, 60, 2)); na = sum((3*a-2)/V >= 1/6 and (3*a+1)/V <= 1/3 for a in range(1, V)); best = max(best, R*ni*na*(V//8+1))
    return best
print('p: bound of Theorem 8 (V), with integer counts, 2p-4:', {p: (math.floor(bound(p)[0]), bound(p)[1], sharper(p), 2*p-4) for p in (100, 200, 300, 500, 1000)})
# Upper bound: the grid of the construction, existence of the formulas at every 40th stage and at the output
for p in (2, 3, 4, 5):
    Y = [0]*(p+1); Y[p] = 1.
    for Q in range(p-1, 0, -1): Y[Q] = Y[Q+1]/(64*(Q+1)**2)
    G = {}
    for Q in range(1, p):
        r = 1+1/(16*(Q+1)**2); m = math.ceil(math.log(64*(Q+1)**2)/math.log(r)); G[Q] = Y[Q]*(Y[Q+1]/Y[Q])**(np.arange(m)/m)    # ratio <= r, Y_{Q+1} starts the next group
    for Q in range(2, p):
        al = np.concatenate([[0], G[Q-1], G[Q]])
        for x in list(G[Q][::40])+[G[Q][-1]]:
            t = al[al < x*(1-1e-12)]; ph = 2*np.arcsin(np.sqrt(t/x)); assert np.diff(np.append(ph, math.pi)).max() <= 1/(2*Q)+1e-12; assert feasible(t, Q-1, x)
    t = np.concatenate([[0], G[p-1]]); assert np.diff(np.append(2*np.arcsin(np.sqrt(t)), math.pi)).max() <= 1/(2*p)+1e-12 and feasible(t, p-1)
    s = 1+sum(map(len, G.values())); print('upper bound construction, p = %d: %d stages, s/(p^3 ln p) = %.1f' % (p, s, s/p**3/math.log(p)))
tot = lambda p: 1+sum(math.ceil(math.log(64*(Q+1)**2)/math.log1p(1/(16*(Q+1)**2))) for Q in range(1, p)); print('s/(p^3 ln p), p = 100, 1000, 10000:', [round(tot(p)/p**3/math.log(p), 1) for p in (100, 1000, 10000)])
