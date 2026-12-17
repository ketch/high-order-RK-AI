"""Parse an msolve output (prime field, -P 1) into (p, vars, elim, den, params) and evaluate the points over F_p.
x_i = -v_i(T)/den(T) for the non-eliminated variables (format checked on a small example), T = linear form."""
import re, ast, flint
def parse(path):
    s = open(path).read().strip().rstrip(':').strip()
    L = ast.literal_eval(s)
    assert L[0] == 0, 'msolve: not zero-dimensional or error: %s' % str(L)[:200]
    p, nv, deg, vs, lf, body = L[1]
    assert body[0] == 1
    elim, den, params = body[1]
    return dict(p=p, nvars=nv, deg=deg, vars=vs, lin=lf, elim=elim[1], den=den[1], params=[q[0][1] for q in params])
def fp_points(P):
    p = P['p']; e = flint.nmod_poly(P['elim'], p); den = flint.nmod_poly(P['den'], p)
    vs = P['vars']; lf = P['lin']
    pts = []
    for fac, mult in e.factor()[1]:
        if fac.degree() != 1: continue
        T = -fac.coeffs()[0]/fac.coeffs()[1]
        dv = den(T)
        vals = {}
        for k, v in enumerate(vs[:-1]): vals[v] = -flint.nmod_poly(P['params'][k], p)(T)/dv
        r = T
        for c, v in zip(lf[:-1], vs[:-1]): r = r-c*vals[v]
        assert lf[-1] % p != 0
        vals[vs[-1]] = r/lf[-1]
        pts.append(vals)
    return pts
def factor_degrees(P):
    e = flint.nmod_poly(P['elim'], P['p']); f = e.factor()[1]
    return sorted([(g.degree(), m) for g, m in f])
