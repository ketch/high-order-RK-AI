"""validate.py: are the generators of exact35.py the systems of order18_35/NOTES.md, Section 7?  (own program; sympy)
1. For the 12 cases: with n2 = w1 = w2 = w3 = 1 (and b = fc) the generators span the same space over Q as the coefficients of the two differential equations and (REC),
   written with sympy polynomials in t and exact integrals.  2. Explicit rational zeros of the systems with only three equations of (REC): all generators vanish there, f (or fc) does not."""
import sympy as sp, exact35 as E
t, c, f, s, g, e1, e2, et = sp.symbols('t c f s g e1 e2 et')
def direct(X, D, recs=range(3, 10), val=None):
    r = {i: sp.Symbol('r%d' % i) for i in range(4, D+1)}; R = sum(r[i]*t**i for i in r); G = t**2-s*t+g
    rhs = R if X != 'X1' else sp.expand(R+(t-c)*sp.diff(R, t)); co = sp.Poly(rhs, t)
    N = t**2+sum(co.coeff_monomial(t**k)/(k-2)*t**k for k in range(3, D+1)); assert sp.expand(t*sp.diff(N, t)-2*N-rhs) == 0
    a = sp.Rational(D+1, D-2) if X == 'X1' else sp.Rational(1, D-2); m = (D-1)*(D-2)-a*f
    ode = [q for q in sp.Poly(sp.expand(f*sp.diff(N, t)-G*sp.diff(R, t, 3)+m*sp.diff(R, t)), t).all_coeffs() if sp.expand(q) != 0]
    h = N if X != 'X3' else sp.expand((t-c)*sp.diff(N, t)); M = {k: sp.integrate(sp.expand(h*(1-t)**k), (t, 0, 1)) for k in range(1, 10)}
    return ode, [sp.expand(k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-et*M[k]) for k in recs]
def rank(L, gens):
    P = [sp.Poly(q, *gens).as_dict() for q in L]; mons = sorted({m for q in P for m in q}); return sp.polys.matrices.DomainMatrix([[sp.QQ(q.get(m, 0).p, q.get(m, 0).q) if m in q else sp.QQ(0) for m in mons] for q in P], (len(P), len(mons)), sp.QQ).rank()
def dehom(names, q):
    v = {'n2': 1, 'w1': 1, 'w2': 1, 'w3': 1, 'b': f*c}; out = 0
    for m, x in q.items():
        z = sp.Integer(x)
        for n, e in zip(names, m): z *= sp.sympify(v.get(n, sp.Symbol(n)))**e
        out += z
    return sp.expand(out)
if __name__ == '__main__':
    for X in ('X1', 'X2', 'X3'):
        for D in (5, 6, 7, 8):
            ode, rec = direct(X, D); out = []
            for coord in 'eS':
                _, names, gens = E.system(X, D, coord); H = [dehom(names, q) for q in gens]
                if coord == 'S': H = [sp.expand(q.subs({sp.Symbol('S'): 2-e1, sp.Symbol('G'): 1-e1+e2, sp.Symbol('H'): et-12}, simultaneous=True)) for q in H]
                H = [q for q in H if q != 0]; sy = sorted(set().union(*[q.free_symbols for q in H+ode+rec]), key=str); out.append((rank(H, sy), rank(ode+rec, sy), rank(H+ode+rec, sy)))
            print(X, 'D =', D, ' rank(generators), rank(direct), rank(both):', *out, 'SAME SPAN' if all(len(set(o)) == 1 for o in out) else 'DIFFERENT')
    # explicit zeros, D = 5, X2 and X3: g = 1, r4 = -3-3s^2, f = 12 r4, r5 = 2 s r4/5
    for X, s0, c0 in (('X2', 1, 0), ('X2', 2, 0), ('X3', 1, sp.Rational(1, 3)), ('X3', 2, 5)):
        r4 = -3-3*s0**2; val = {g: 1, s: s0, sp.Symbol('r4'): r4, f: 12*r4, sp.Symbol('r5'): sp.Rational(2*s0*r4, 5), c: c0}; ode, rec = direct(X, 5, range(3, 6)); rec = [q.subs(val) for q in rec]
        sol = sp.solve(rec, [e1, e2, et], dict=True); val.update(sol[0]); _, names, gens = E.system(X, 5, 'e', drop=4)
        z = [dehom(names, q).subs(val) for q in gens]; full = [q.subs(val) for q in direct(X, 5)[1]]
        print(X, 'D = 5, s =', s0, 'c =', c0, ' ODE residuals', {q.subs(val) for q in ode}, ' generators (three equations of (REC)):', set(z), ' f =', val[f], ' the other four equations of (REC) nonzero:', sum(q != 0 for q in full))
