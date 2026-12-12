"""README Section 6: the dependent A2 branch (own derivation and exact computation over Q).

1. Rederives the shape of f when the four columns (3) are dependent: for w != 0 solves the dependence directly
   (no use of the README recurrence) and compares with the README recurrence; for w = 0 the two-term shape.
2. For each (m,n), 1<=m<n<=5, forms the 8x5 matrix of the eight paired tests against g in V_5 and computes the gcd
   of its 5x5 minors (w-power removed), factors it, and for every irreducible factor h checks exactly:
   rank 4 over Q[w]/(h) (all 5x5 minors divisible by h, some 4x4 minor not), and rank 5 after adjoining the
   coupling row B(Jf, t^j) (some 5x5 minor of the 9-row matrix not divisible by h).
3. Zero node: f = t^m + r t^n.
4. Positive control: deleting the first of the eight equations leaves a partner at every factor (rank <= 4 of the
   remaining 7 rows is automatic since rank of 8 rows is 4) -- checked as rank of the 7-row matrix < 5.
"""
import itertools
import sympy as sp
from lib import t, J, B

w, r = sp.symbols('w r')
gs = sp.symbols('g1:6')

def dependent_shape(m, n):
    """solve (t-w)(t f - (m+1) J f) = D J^2 f for f = t^m + sum_{i>m} f_i t^i (physical coordinates), D free."""
    fi = sp.symbols(f'f{m+1}:{n+1}')
    D = sp.symbols('D')
    f = t**m + sum(fi[i - m - 1] * t**i for i in range(m + 1, n + 1))
    expr = sp.expand((t - w) * (t * f - (m + 1) * J(f)) - D * J(J(f)))
    eqs = sp.Poly(expr, t).all_coeffs()
    sol = sp.solve(eqs, list(fi) + [D], dict=True)
    sol = [s_ for s_ in sol if sp.simplify(s_.get(fi[-1], fi[-1])) != 0]  # degree exactly n
    return f, sol

def readme_shape(m, n):
    D = (n - m) * (n + 2)
    a = {m: sp.Integer(1)}
    for i in range(m, n):
        a[i + 1] = sp.Rational((i - m) * (i + 2) - D, (i + 1) * (i + 1 - m)) * a[i]
    return sp.expand(sum(a[i] * (t / w)**i for i in a) * w**m), D

def tests(f, wv):
    args = [(t - wv) * f, (t - wv) * t * f, (t - wv) * J(f), (t - wv) * t**2 * f, (t - wv) * t * J(f),
            J(J(f)), t * J(J(f)), J(J(J(f)))]
    return sp.Matrix([[B(h, t**j) for j in range(1, 6)] for h in args])

from sympy.polys.matrices import DomainMatrix

def minors(M, k):
    var = list(M.free_symbols)
    dom = sp.QQ[var[0]] if var else sp.QQ
    dM = DomainMatrix.from_Matrix(M).convert_to(dom)
    out = []
    for rows in itertools.combinations(range(M.rows), k):
        for cols in itertools.combinations(range(M.cols), k):
            sub = dM.extract(list(rows), list(cols))
            out.append(dom.to_sympy(sub.det()))
    return out

def poly_gcd_list(L, var):
    g = sp.Integer(0)
    for p in L:
        if p != 0:
            g = sp.gcd(g, p)
    return g

def divisible(p, h, var):
    if p == 0:
        return True
    return sp.rem(sp.Poly(p, var), sp.Poly(h, var)) == 0

def analyse(M, var, coupling_row):
    mins5 = minors(M, 5)
    if all(p == 0 for p in mins5):
        return 'all', None
    g = poly_gcd_list(mins5, var)
    g = sp.Poly(g, var)
    # remove powers of the parameter (nonzero)
    while g.degree() > 0 and g.eval(0) == 0:
        g = sp.Poly(sp.quo(g.as_expr(), var), var)
    if g.degree() <= 0:
        return 'empty', None
    facs = sp.factor_list(g.as_expr())[1]
    info = []
    mins4 = minors(M, 4)
    M9 = M.col_join(coupling_row)
    mins5_9 = minors(M9.extract(list(range(9)), list(range(5))), 5)
    M7 = M.extract(list(range(1, 8)), list(range(5)))
    mins5_7 = minors(M7, 5)
    for h, e in facs:
        r4 = not all(divisible(p, h, var) for p in mins4)
        r5c = not all(divisible(p, h, var) for p in mins5_9)
        r7 = all(divisible(p, h, var) for p in mins5_7)
        info.append((sp.Poly(h, var).degree(), e, str(h) if sp.Poly(h, var).degree() <= 2 else '...', r4, r5c, r7))
    return g.degree(), info

if __name__ == '__main__':
    print('(m,n) | shape check | nonzero node: gcd degree; factors (deg, mult, h, rank4, rank5 with coupling, 7-row control rank<5)')
    for m in range(1, 5):
        for n in range(m + 1, 6):
            f, sol = dependent_shape(m, n)
            fr, D = readme_shape(m, n)
            assert len(sol) == 1, (m, n, sol)
            fs = sp.expand(f.subs(sol[0]))
            shape_ok = sp.simplify(fs - fr) == 0 and sol[0][sp.Symbol('D')] == D
            M = tests(fs, w)
            M = sp.Matrix(M.rows, M.cols, lambda i, j: sp.factor(sp.together(M[i, j])))
            den = sp.lcm([sp.denom(sp.together(x)) for x in M])
            Mp = (M * den).applyfunc(sp.expand)
            cr = sp.Matrix([[sp.expand(B(J(fs), t**j) * den) for j in range(1, 6)]])
            res = analyse(Mp, w, cr)
            # zero node
            f0 = t**m + r * t**n
            M0 = tests(f0, 0).applyfunc(sp.expand)
            cr0 = sp.Matrix([[sp.expand(B(J(f0), t**j)) for j in range(1, 6)]])
            res0 = analyse(M0, r, cr0)
            print(f'({m},{n}) | {shape_ok} | {res} | zero node: {res0}')
            if res0[0] == 'all':
                # coupling must vanish on every partner of the 8 equations: rank of [M0; cr0] equals rank of M0 at generic r
                r8 = M0.rank(); r9 = M0.col_join(cr0).rank()
                print(f'      zero node, all case: generic rank of 8 rows {r8}, with coupling row {r9} (equal => B(Jf,g)=0 on all partners)')
