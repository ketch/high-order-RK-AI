"""Check B of realization/rkn/order7/NOTES.md: own generator of the RKN order conditions of linear problems.

Written from the definitions only (not from the author's code).  For y'' = M(t) y, an explicit s-stage RKN method
(A = abar strictly lower triangular, c, d = y' weights, b = y weights) has order p iff for every word w in the letters
A, C with deg w = 2 #A + #C:
    d . (w 1) = int_0^1 Q_w          (deg w <= p-1)
    b . (w 1) = int_0^1 (1-t) Q_w    (deg w <= p-2)
where Q_w = w(J^2, t) 1, J^2 = double integration from 0 (letter C acts as multiplication by t).
The column w 1 is computed by applying the letters right to left (C -> multiply by c entrywise, A -> matrix product).

Structured options (all as polynomial equations, cleared of denominators only by the caller):
  bhat0 : b = d (I - C) substituted
  dropb : leave out the b-conditions (only meaningful with bhat0)
  c6=1, c1=0, ci=x : node values;  Rij : c_j := c_i
  rho0  : (dA)_j - d_j (1-c_j)^2/2 = 0, all j
  FF    : (c_k - c_1) v_k = 0, u_k - (c_1/3) v_k = 0,  v = A1 - c^2/2, u = Ac - c^3/6
  ROWS  : (c_j - c_6) (rho0)_j = 0, (1-c_6)^2 (rho1)_j - 2 p_1(c_6) (rho0)_j = 0,
          rho0 = dA - d p0(C), rho1 = dCA - d p1(C), p_m = (J*)^2 t^m, J* f = int_t^1 f
  TF    : v = 0 (A1 = c^2/2), (c_k - c_2) u_k = 0, w2_k - (c_2/2) u_k = 0, w2 = Ac^2 - c^4/12
Usage as a module: system(p, s, opts) -> (list of sympy expressions, list of variable symbols).
"""
import itertools
import sympy as sp

t = sp.Symbol('t')


def words(maxdeg):
    """All words (tuples of 'A','C') with 2#A + #C <= maxdeg."""
    out = [()]
    frontier = [()]
    while frontier:
        new = []
        for w in frontier:
            for L, dg in (('A', 2), ('C', 1)):
                w2 = w + (L,)
                if sum(2 if x == 'A' else 1 for x in w2) <= maxdeg:
                    new.append(w2)
        out += new
        frontier = new
    return out


def deg(w):
    return sum(2 if x == 'A' else 1 for x in w)


def J2(q):
    s1 = sp.integrate(q, (t, 0, t))
    return sp.expand(sp.integrate(s1, (t, 0, t)))


def Jstar(q):
    return sp.expand(sp.integrate(q, (t, t, 1)))


def Qw(w):
    q = sp.Integer(1)
    for L in reversed(w):
        q = J2(q) if L == 'A' else sp.expand(t * q)
    return q


def make_vars(s):
    c = [sp.Symbol(f'c{i}') for i in range(1, s + 1)]
    d = [sp.Symbol(f'd{i}') for i in range(1, s + 1)]
    b = [sp.Symbol(f'b{i}') for i in range(1, s + 1)]
    A = sp.zeros(s, s)
    for i in range(s):
        for j in range(i):
            A[i, j] = sp.Symbol(f'a{i+1}_{j+1}')
    return A, c, d, b


def colvec(w, A, c):
    s = len(c)
    v = sp.Matrix([1] * s)
    for L in reversed(w):
        if L == 'A':
            v = A * v
        else:
            v = sp.Matrix([c[i] * v[i] for i in range(s)])
    return v


def pm(m):
    """p_m = (J*)^2 t^m."""
    return Jstar(Jstar(t ** m))


def conditions(p, s, A, c, d, b, dropb=False):
    eqs = []
    for w in words(p - 1):
        x = colvec(w, A, c)
        q = Qw(w)
        eqs.append(sp.expand(sum(d[i] * x[i] for i in range(s)) - sp.integrate(q, (t, 0, 1))))
        if deg(w) <= p - 2 and not dropb:
            eqs.append(sp.expand(sum(b[i] * x[i] for i in range(s)) - sp.integrate((1 - t) * q, (t, 0, 1))))
    return eqs


def structure(opts, A, c, d, b):
    s = len(c)
    one = sp.Matrix([1] * s)
    cv = sp.Matrix(c)
    C = sp.diag(*c)
    dr = sp.Matrix([d]).reshape(1, s)
    extra = []
    v = A * one - sp.Matrix([ci ** 2 / 2 for ci in c])
    u = A * cv - sp.Matrix([ci ** 3 / 6 for ci in c])
    w2 = A * sp.Matrix([ci ** 2 for ci in c]) - sp.Matrix([ci ** 4 / 12 for ci in c])
    p0, p1 = pm(0), pm(1)
    rho0 = dr * A - sp.Matrix([[d[j] * p0.subs(t, c[j]) for j in range(s)]])
    rho1 = dr * C * A - sp.Matrix([[d[j] * p1.subs(t, c[j]) for j in range(s)]])
    if 'rho0' in opts:
        extra += list(rho0)
    if 'FF' in opts:
        extra += [(c[k] - c[0]) * v[k] for k in range(s)]
        extra += [u[k] - c[0] / 3 * v[k] for k in range(s)]
    if 'TF' in opts:
        extra += list(v)
        extra += [(c[k] - c[1]) * u[k] for k in range(s)]
        extra += [w2[k] - c[1] / 2 * u[k] for k in range(s)]
    if 'ROWS' in opts:
        cs = c[s - 1]
        extra += [(c[j] - cs) * rho0[j] for j in range(s)]
        extra += [(1 - cs) ** 2 * rho1[j] - 2 * p1.subs(t, cs) * rho0[j] for j in range(s)]
    return [sp.expand(e) for e in extra]


def system(p, s, opts):
    """opts: comma-separated string.  Returns (equations, variables) after all substitutions."""
    opts = [o for o in opts.split(',') if o]
    A, c, d, b = make_vars(s)
    dropb = 'dropb' in opts
    eqs = conditions(p, s, A, c, d, b, dropb=dropb) + structure(opts, A, c, d, b)
    sub = {}
    if 'bhat0' in opts:
        for i in range(s):
            sub[b[i]] = d[i] * (1 - c[i])
    # node substitutions: values first, then pairs Rij (c_j -> c_i)
    nodesub = {}
    for o in opts:
        if o.startswith('c') and '=' in o:
            k, val = o.split('=')
            nodesub[sp.Symbol(k)] = sp.Rational(val)
    for o in opts:
        if o.startswith('R') and len(o) == 3:
            i, j = int(o[1]), int(o[2])
            nodesub[c[j - 1]] = c[i - 1]
    # resolve chains (e.g. c1=0 and R16: c6 -> c1 -> 0)
    for _ in range(4):
        nodesub = {k: sp.sympify(v).subs(nodesub) for k, v in nodesub.items()}
    out = []
    for e in eqs:
        e2 = sp.expand(sp.sympify(e).subs(sub).subs(nodesub))
        if e2 != 0:
            out.append(e2)
    vars_ = sorted(set().union(*[e.free_symbols for e in out]), key=lambda x: x.name)
    return out, vars_


def to_int_poly(e, vars_):
    """Clear denominators: return sympy Poly with integer coefficients (primitive up to sign not enforced)."""
    P = sp.Poly(e, *vars_, domain='QQ')
    den = 1
    for cf in P.coeffs():
        den = sp.ilcm(den, sp.fraction(cf)[1])
    return sp.Poly(P * den, *vars_, domain='ZZ')


if __name__ == '__main__':
    import sys
    p, s, opts = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    eqs, vs = system(p, s, opts)
    print(len(vs), 'variables', len(eqs), 'equations')
