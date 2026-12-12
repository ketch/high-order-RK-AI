"""Own recomputation of README Section 6: the A2 dependent shapes, the gcd table of the eight
middle moments, the coupling row, and the orbit degrees.  Laptop, sympy, exact over Q."""
import sympy as S, itertools as it
from polyops import *
w, r = S.symbols('w r')

def tests(f, node):
    tw = lambda p: mul(lin(node), p)
    return [tw(f), tw(T(f)), tw(J(f)), tw(T(f, 2)), tw(T(J(f))), J(J(f)), T(J(J(f))), J(J(J(f)))]

from sympy.polys.matrices import DomainMatrix
def matrix(hs):
    return S.Matrix([[S.expand(B(h, mono(j))) for j in range(1, 6)] for h in hs])

def gcd_minors(M, var):
    dom = S.QQ[var]
    DM = DomainMatrix.from_list_sympy(M.rows, 5, M.tolist(), domain=dom)
    g = dom.zero
    for rows in it.combinations(range(M.rows), 5):
        d = DM.extract(list(rows), list(range(5))).det()
        g = dom.gcd(g, d)
    return dom.to_sympy(g)

# check of K: B(K, t^j) = 0, j=1..6; K'(0)=K(1)=1
assert all(B(K, mono(j)) == 0 for j in range(1, 7)) and K[1] == 1 and sum(K.values()) == 1
print("[X] K pairs to zero with t^1..t^6, K'(0)=K(1)=1")
total = 0
for m, n in it.combinations(range(1, 6), 2):
    D = (n-m)*(n+2)
    a = {m: S.Integer(1)}
    for i in range(m, n):
        a[i+1] = a[i]*S.Rational((i-m)*(i+2)-D, (i+1)*(i+1-m))
    assert all(a[i] != 0 for i in range(m, n+1)), (m, n)
    assert (n-m)*(n+2)-D == 0
    f = {i: a[i]*w**(n-i) for i in a}   # scaled by w^n: polynomial entries
    # check the defining relation (t-w)(tf-(m+1)Jf) = D J^2 f
    lhs = add(mul(lin(w), add(T(f), scal(-(m+1), J(f)))), scal(-D, J(J(f))))
    assert all(S.expand(c) == 0 for c in lhs.values())
    M = matrix(tests(f, w))
    g = gcd_minors(M, w)
    gp = S.Poly(g, w)
    # remove powers of w
    while gp.degree() > 0 and gp.eval(0) == 0:
        gp = S.Poly(S.cancel(gp.as_expr()/w), w)
    fac = S.factor_list(gp.as_expr())[1]
    # zero node: f = t^m + r t^n
    f0 = {m: S.Integer(1), n: r}
    M0 = matrix(tests(f0, 0))
    if M0.rank() < 5:
        z = 'all'
    else:
        g0 = gcd_minors(M0, r); gp0 = S.Poly(g0, r)
        while gp0.degree() > 0 and gp0.eval(0) == 0:
            gp0 = S.Poly(S.cancel(gp0.as_expr()/r), r)
        z = S.factor(gp0.as_expr())
    print("(m,n)=(%d,%d) nonzero node: gcd degree %d, factors %s; zero node: %s" % (
        m, n, gp.degree(), [(S.degree(h, w), e) for h, e in fac], z))
    # coupling row: rank over each factor
    for h, e in fac:
        if S.degree(h, w) == 0: continue
        # rank over Q[w]/(h) via random-free exact approach: substitute a root symbolically using RootOf
        # -> use modular-free exact method: compute rank of M mod h by Groebner-free elimination
        dg = S.degree(h, w)
        Mh = M.applyfunc(lambda x: S.rem(x, h, w))
        Jrow = S.Matrix([[S.rem(S.expand(B(J(f), mono(j))), h, w) for j in range(1, 6)]])
        def rank_mod(A):
            # Gaussian elimination over Q[w]/(h), h irreducible
            A = [list(row) for row in A.tolist()]
            rk = 0; cols = len(A[0])
            for c in range(cols):
                piv = next((i for i in range(rk, len(A)) if S.rem(A[i][c], h, w) != 0), None)
                if piv is None: continue
                A[rk], A[piv] = A[piv], A[rk]
                inv = S.invert(A[rk][c], h, w)
                A[rk] = [S.rem(x*inv, h, w) for x in A[rk]]
                for i in range(len(A)):
                    if i != rk and S.rem(A[i][c], h, w) != 0:
                        fct = A[i][c]
                        A[i] = [S.rem(x - fct*y, h, w) for x, y in zip(A[i], A[rk])]
                rk += 1
            return rk
        r8 = rank_mod(Mh); r9 = rank_mod(Mh.col_join(Jrow))
        total += dg if r9 == 5 else 0
        print("    factor degree %d: rank of 8 rows %d, with B(Jf,t^j) %d%s" % (dg, r8, r9, "" if r9 == 5 else "  -> excluded (coupling)"))
print("total degree of nonzero-node orbits kept:", total)

# The linear factor in (1,5), the zero-node rational roots with the coupling row, and the four "all" cases.
m, n = 1, 5; D = (n-m)*(n+2); a = {1: S.Integer(1)}
for i in range(1, 5):
    a[i+1] = a[i]*S.Rational((i-1)*(i+2)-D, (i+1)*i)
f = {i: a[i]*w**(n-i) for i in a}
M = matrix(tests(f, w)); Jr = S.Matrix([[S.expand(B(J(f), mono(j))) for j in range(1, 6)]])
print("(1,5) at w=1: rank 8 rows", M.subs(w, 1).rank(), "with coupling row", M.col_join(Jr).subs(w, 1).rank())
for (m, n, rv) in [(1, 4, -165), (1, 5, -165), (2, 5, -110)]:
    f0 = {m: S.Integer(1), n: S.Integer(rv)}
    M0 = matrix(tests(f0, 0)); Jr = S.Matrix([[B(J(f0), mono(j)) for j in range(1, 6)]])
    print("zero node (%d,%d) r=%d: rank 8 rows %d, with coupling row %d" % (m, n, rv, M0.rank(), M0.col_join(Jr).rank()))
for m in range(1, 5):
    f0 = {m: S.Integer(1), m+1: r}
    M0 = matrix(tests(f0, 0)); Jr = S.Matrix([[S.expand(B(J(f0), mono(j))) for j in range(1, 6)]])
    print("all case (%d,%d): generic rank 8 rows %d, with coupling row %d" % (m, m+1, M0.rank(), M0.col_join(Jr).rank()))
