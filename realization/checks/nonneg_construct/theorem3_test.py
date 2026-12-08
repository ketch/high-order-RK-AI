"""Theorem 3: numerical tests of steps 2-4 on Gauss-Legendre nodes and an explicit form of the count. Proofs: CHECK.md.
usage: python3 theorem3_test.py"""
import numpy as np, math
from scipy.optimize import linprog
r3 = [9, 0]; r4 = 0; r4b = 0
for k in range(3, 301):
    h = math.pi/(k+.5); y = np.sort(np.polynomial.legendre.leggauss(k)[0]); xi = (1+y)/2; phi = 2*np.arcsin(np.sqrt(xi)); i = np.arange(1, k+1)
    assert (phi > (i-.5)*h).all() and (phi < i*h).all()
    r3 = [min(r3[0], xi[0]/h**2), max(r3[1], xi[1]/h**2)]; assert xi[0] >= h*h/40 and xi[1] <= h*h
    assert xi[-2] >= 1 - h*h                 # so i <= k-1 exists when x - tau > x h^2
    # worst tau for the interval i is just above xi_{i-1} (or 0); the new node is at most xi_{i+1}
    for a in range(0, k-1):
        for tau in np.linspace(xi[a-1] if a else 0, xi[a], 12)[:-1] + 1e-15:
            if 1 - tau > h*h: r4 = max(r4, (xi[a+1]-tau)/(h*math.sqrt(1-tau)))
print('step 3: xi_1/h^2 >=', r3[0], '(used 1/40), xi_2/h^2 <=', r3[1], '(used 1); step 4: (x\'-tau)/(h sqrt(x(x-tau))) <=', r4, '(used 4)')
# step 2 by linear programming: degree 2k-2, nodes allowed on a fine grid of [0, 1.5] outside one interval [xi_i, xi_{i+1}]; infeasible. Control: degree 2k-3 or a shorter gap is feasible
def feas(S, n):
    V = np.polynomial.chebyshev.chebvander(2*S-1, n).T; r = np.array([0 if j % 2 else 1/(1-j*j) for j in range(n+1)], float)
    # least l1 residual of the moment equations with nonnegative weights
    m = n+1; R = linprog(np.r_[np.zeros(len(S)), np.ones(2*m)], A_eq=np.c_[V, np.eye(m), -np.eye(m)], b_eq=r, bounds=(0, None), method='highs'); assert R.status == 0; return R.fun
for k in (3, 4, 6):
    xi = (1 + np.sort(np.polynomial.legendre.leggauss(k)[0]))/2; g = np.union1d(np.linspace(0, 1.5, 3001), xi)
    full = []; short = []
    for a in range(k-1):
        l, u = xi[a], xi[a+1]; e = (u-l)*.05
        full.append(feas(g[(g < l) | (g > u)], 2*k-2)); short.append(feas(g[(g < l+e) | (g > u-e)], 2*k-2))
    print(f'k {k}: least moment residual without nodes in [xi_i, xi_i+1]: {min(full):.1e} (> 0: impossible); gap shortened by 5% at both ends: {max(short):.1e}')
# explicit count, valid when h <= 1/18
def lower(p):
    L = p//2; m = (p-1-L)//2; k = (m-1)//2 + 1; h = math.pi/(k+.5)
    if h > 1/18: return None
    J0 = 2 + max(0, math.ceil(math.log2(math.log2(22/(36*h))))); n = math.floor(math.log(1/(4*h))/math.log(1+73*h*h)) + 1
    E = 1/h; st = 0                      # the recursion itself
    while E > 72*h*h: E = 4*h*math.sqrt(E*(1+E)); st += 1
    assert st <= J0
    return h, J0, n, (L-J0)*n
for p in (400, 470, 600, 1000, 3000, 10**4, 10**5, 10**6):
    r = lower(p); print(p, r if r is None else f'h {r[0]:.2e} J0 {r[1]} nodes per j {r[2]} bound {r[3]}  bound/(p^3 log p) {r[3]/(p**3*math.log(p)):.2e}')
print('limit of the constant: 1/(2*73*64*pi^2) =', 1/(2*73*64*math.pi**2))
