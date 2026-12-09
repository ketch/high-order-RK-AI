"""validate17.py: are the generators of exact17.py the systems Y0, Y1, Y2 of order17_32/NOTES.md, Section 5?  (own program; sympy; exact)
1. The equations are built from v0 itself: u0 = J^2 v0 with D = deg u0, nu0 = (t^2-st+g)v0-m u0, and the relation t nu0-2J nu0-f(t-c)u0-om J u0 = 0 (equation (U)), with exact integrals for (REC).
   With w = f u0 (om u0 for Y2), n1 = w1 = w2 = w3 = 1, b = fc, they span the same space over Q as the generators (12 cases, both coordinates for (REC)).
2. Small cases: rank over Q (fractions, sympy DomainMatrix), not modulo a prime, with and without the row of the target.
3. Zeros of the systems with equations of (REC) removed: see control17.py."""
import sympy as sp, numpy as np, exact17 as E
from sympy.polys.matrices import DomainMatrix
t, c, f, s, g, e1, e2, et, T = sp.symbols('t c f s g e1 e2 et T')
J = lambda p: sp.expand(sum(a*t**(m[0]+1)/(m[0]+1) for m, a in sp.Poly(sp.expand(p), t).terms()))
def direct(X, D, recs=range(3, 10)):
    r = {i: sp.Symbol('r%d' % i) for i in range(3, D+1)}; w = sum(r[i]*t**i for i in r); fv0 = sp.diff(w, t, 2)                      # f v0, f u0 = w
    cc = 0 if X == 'Y0' else c; m = sp.Symbol('m'); fnu = sp.expand((t**2-s*t+g)*fv0-m*w)                                          # f nu0
    # (U) multiplied by f:  t(f nu0)-2J(f nu0) = f*(f(t-c)u0) = f (t-c) w   or   f J w
    rhs = sp.expand((t-cc)*w) if X != 'Y2' else J(w); eq = sp.Poly(sp.expand(t*fnu-2*J(fnu)-f*rhs), t).all_coeffs()[::-1]
    a = sp.Rational(1, D-1) if X == 'Y2' else sp.Rational(D+1, D-1); top = sp.solve(eq[D+1], m); assert len(top) == 1 and sp.simplify(top[0]-(D*(D-1)-a*f)) == 0      # r_D != 0
    ode = [q for q in (sp.expand(q.subs(m, top[0])) for q in eq) if q != 0]+[sp.expand(sp.Poly(fnu, t).coeff_monomial(t)-f)]             # the last one: nu0 = t+...
    # nu0 from (U) and nu0 = t+..: t N-2J N has the coefficient N_k (k-1)/(k+1) at t^(k+1)
    R = sp.Poly(rhs, t); N = t+sum(R.coeff_monomial(t**(k+1))*sp.Rational(k+1, k-1)*t**k for k in range(2, D+1)); assert sp.expand(t*N-2*J(N)-rhs) == 0
    M = {k: sum(q*sp.beta(mm[0]+1, k+1).rewrite(sp.gamma) for mm, q in sp.Poly(N, t).terms()) for k in range(1, 10)}; return ode, [sp.expand(k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-et*M[k]) for k in recs]
def rank(L, gens):
    P = [sp.Poly(q, *gens).as_dict() for q in L]; mons = sorted({m for q in P for m in q}); return DomainMatrix([[sp.QQ(q[m].p, q[m].q) if m in q else sp.QQ(0) for m in mons] for q in P], (len(P), len(mons)), sp.QQ).rank()
def dehom(names, q):
    v = {'n1': 1, 'w1': 1, 'w2': 1, 'w3': 1, 'b': f*c}; out = 0
    for m, x in q.items():
        z = sp.Integer(x)
        for n, e in zip(names, m): z *= sp.sympify(v.get(n, sp.Symbol(n)))**e
        out += z
    return sp.expand(out)
if __name__ == '__main__':
    for X in ('Y0', 'Y1', 'Y2'):
        for D in (4, 5, 6, 7):
            ode, rec = direct(X, D); out = []
            for coord in 'eS':
                _, names, gens = E.system(X, D, coord); H = [dehom(names, q) for q in gens]
                if coord == 'S': H = [sp.expand(q.subs({sp.Symbol('S'): 2-e1, sp.Symbol('G'): 1-e1+e2, sp.Symbol('H'): et-12}, simultaneous=True)) for q in H]
                H = [q for q in H if q != 0]; sy = sorted(set().union(*[q.free_symbols for q in H+ode+rec]), key=str); out.append((rank(H, sy), rank(ode+rec, sy), rank(H+ode+rec, sy)))
            print(X, 'D =', D, ' rank(generators), rank(direct), rank(both):', *out, 'SAME SPAN' if all(len(set(o)) == 1 for o in out) else 'DIFFERENT', flush=True)
    for X, D, deg in (('Y2', 4, (2, 2, 1, 0)), ('Y2', 5, (2, 2, 1, 0)), ('Y2', 6, (2, 2, 1, 0)), ('Y0', 4, (2, 2, 2, 0)), ('Y0', 5, (2, 2, 2, 0)), ('Y0', 6, (2, 2, 2, 0))):
        sizes, names, gens = E.system(X, D, 'e'); tm = [0]*len(names)
        for v, e in (('n1', deg[0]), ('w1', deg[1]-1), ('f', 1), ('w2', deg[2])): tm[names.index(v)] += e
        cols, index, ptr, col, val, _ = E.matrix(sizes, gens, deg, E.order('-3-1-0+2', sizes)); rows = [{int(a): sp.QQ(int(b)) for a, b in zip(col[ptr[i]:ptr[i+1]], val[ptr[i]:ptr[i+1]])} for i in range(len(ptr)-1)]; n = len(cols)
        rk = lambda R: DomainMatrix(dict(enumerate(R)), (len(R), n), sp.QQ).rank()
        # second row: a monomial that should not be in the row space (f replaced by w1: n1^2 w1^2 ..)
        tn = list(tm); tn[names.index('f')] -= 1; tn[names.index('w1')] += 1
        print(X, 'D =', D, deg, ' rank over Q:', rk(rows), ' with the row of the target:', rk(rows+[{index[tuple(tm)]: sp.QQ(1)}]), ' with the row of w1 instead of f:', rk(rows+[{index[tuple(tn)]: sp.QQ(1)}]), flush=True)
