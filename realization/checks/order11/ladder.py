"""Symbolic check of relations (1), (3)-(5) and of Steps 2, 3 of Theorem 2 (realization/order11/PROOF.md), both types, symbolic m.   python3 ladder.py
Only m+k enters (3), (4), so with M = m+eps and moments numbered from 0 the two types give the SAME algebraic system:
  rows w = u_{g-2} (2 moments), a = u_{g-1} (3), n = u_g (4), s = u_{g+1} (5);  nodes x2, x1, x0, xs;
  (3) nu_{k+1}(u_j) = al_j nu_k(u_{j-1}),  (4) (M+k+1) nu_{k+1}(u_j) - x_j nu_k(u_j) = be_j nu_k(u_{j-1}),  (c) be_j = (x_{j-1}-x_j) t_j for some t_j.
Scaling the rows makes every al_j 0 or 1. Claim checked by Groebner bases over Q: if no two adjacent n_k vanish (Step 1), s != 0 (statement (a)) and M+1..M+5 != 0,
then al_{g+1} = 0, be_{g+1} = 0, xs = 0 and s = (s0,0,0,0,0). (In type 0 this makes u_{g+1} exceptional; in type 1 mu_1 = u* D z = xs(...) = 0 contradicts s0 != 0.)"""
import itertools, sympy as sp
t, M, m = sp.symbols('t M m')
# (1): ell_m((1-t)^i J t^a) = ell_m((1-t)^{i+1} t^a)/(m+i+1), via Beta integrals, symbolic m
B = lambda a, n: sp.factorial(a)/sp.prod([n+r for r in range(1, a+2)])          # int t^a (1-t)^n
for i in range(6):
    for a in range(6): assert sp.simplify(B(a+1, m+i)/(a+1) - B(a, m+i+1)/(m+i+1)) == 0
# (3),(4): mu_{k+1}(u_j) = (m+k+1) al mu_k(u_{j-1}); mu_{k+1}(u_j) - x mu_k(u_j) = be mu_k(u_{j-1}); nu_k = mu_k/(m+k)!
al, be, x, f, n0, p0 = sp.symbols('al be x f n0 p0')      # f = (m+k)!, mu_k = f n0, mu_k(prev) = f p0, (m+k+1)! = f (m+k+1) 
k = sp.Symbol('k'); n1 = sp.Symbol('n1'); mu1 = f*(m+k+1)*n1
assert sp.simplify((mu1-(m+k+1)*al*f*p0)/(f*(m+k+1)) - (n1-al*p0)) == 0 and sp.simplify((mu1-x*f*n0-be*f*p0)/f - ((m+k+1)*n1-x*n0-be*p0)) == 0

x2, x1, x0, xs, T1, T0, Ts = X = sp.symbols('x2 x1 x0 xs T1 T0 Ts')
w, a, n, s = [sp.symbols(f'{c}0:{l}') for c, l in (('w', 2), ('a', 3), ('n', 4), ('s', 5))]
z = sp.symbols('z0:3')
def system(als, drop_c=None):
    eq = []
    for (u, v, A, xj, xp, T, nm) in ((a, w, als[0], x1, x2, T1, 1), (n, a, als[1], x0, x1, T0, 0), (s, n, als[2], xs, x0, Ts, 's')):
        b = T if drop_c == nm else (xp-xj)*T
        for j in range(len(v)): eq += [u[j+1]-A*v[j], (M+j+1)*u[j+1]-xj*u[j]-b*v[j]]
    return eq
def unit(eq, nonzero):
    """is eq + {nonzero invertible} the unit ideal? linear substitutions first"""
    eq = [sp.expand(e) for e in eq]; nz = sp.prod(nonzero); sub = True
    while sub:
        sub = False
        for e in eq:
            for v in list(w)+list(a)+list(n)+list(s)+list(X):
                if e != 0 and sp.degree(e, v) == 1 and sp.Poly(e, v).LC().is_number:
                    r = sp.solve(e, v)[0]; eq = [sp.expand(g.subs(v, r)) for g in eq]; nz = sp.expand(nz.subs(v, r)); sub = True; break
            if sub: break
    if nz == 0: return True
    eq = [e for e in eq if e != 0]; eq.append(1-z[0]*nz); vs = sorted(set().union(*[e.free_symbols for e in eq]), key=lambda v: (v != z[0], str(v)))
    return sp.groebner(eq, *vs, order='grevlex').exprs == [1]
pos = [M+1, M+2, M+3, M+4, M+5]; covers = [(1, 2), (1, 3), (0, 2)]               # minimal vertex covers of the path 0-1-2-3
surv = 0
for als in itertools.product((0, 1), repeat=3):
    E = system(als)
    for c in covers:
        for i in range(5):
            nzs = [n[c[0]], n[c[1]], s[i]]+pos; be_s = (x0-xs)*Ts
            if unit(E, nzs): continue
            surv += 1; assert als[2] == 0 and i == 0, (als, c, i)
            for g in (xs, be_s, x0-x1) : assert unit(E, nzs+[g]), (als, c, i, g)
            assert unit(E, nzs+[n[0]-0]) is False                                   # geometric opening u_g exists
            print('consistent only with al*=0, be*=0, xs=0, x_g=x_{g-1}: al =', als, 'nonzero n', c)
assert surv
# controls: without (c) at the last row, or at u_g, a solution with al* = 1 exists
for d in ('s', 0): print('control, (c) dropped at row', d, ': system with al=(1,1,1) inconsistent?', unit(system((1, 1, 1), d), [n[1], n[2], s[1]]+pos)); assert not unit(system((1, 1, 1), d), [n[1], n[2], s[1]]+pos)
print('ALL ASSERTIONS PASSED')
