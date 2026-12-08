"""Exact explicit method, 7 stages, order 5, b >= 0 and every entry of A below the diagonal positive.
Construction: c2 = c4, b2 = b4 = 0, stages 3,5,6,7 have (Ac)_j = c_j^2/2. With the parameters below the remaining
conditions are linear in the rows 5,6,7 (columns 2,3,4) once a65 is a root of a cubic that splits over Q.
Checks: all 17 order conditions from the definition, positivity. Run: python3 order5_example.py"""
import sympy as sp
from sympy import Rational as Q
def trees(n):
    """rooted trees with n vertices as sorted tuples of subtrees"""
    if n == 1: return [()]
    out = set()
    def rec(rem, maxkey, acc):
        if rem == 0: out.add(tuple(sorted(acc))); return
        for k in range(1, rem+1):
            for t in trees(k): rec2(rem-k, acc+[t])
    def rec2(rem, acc):
        if rem == 0: out.add(tuple(sorted(acc))); return
        for k in range(1, rem+1):
            for t in trees(k): rec2(rem-k, acc+[t])
    rec2(n-1, [])
    return sorted(out)
def size(t): return 1+sum(size(x) for x in t)
def gam(t):
    g = size(t)
    for x in t: g *= gam(x)
    return g
def phi(t, A):
    s = len(A); v = [1]*s
    for x in t:
        w = phi(x, A); v = [v[i]*sum(A[i][j]*w[j] for j in range(i)) for i in range(s)]
    return v
def order_defects(A, b, p):
    return [(t, sum(bi*x for bi, x in zip(b, phi(t, A)))-Q(1, gam(t))) for n in range(1, p+1) for t in trees(n)]
def method():
    c3, c5, c6, c7, g = Q(1,5), Q(19,25), Q(22,25), Q(11,25), Q(2,5)
    a42, a43, a75, a76 = Q(9,25), Q(1,100), Q(1,200), Q(1,200)
    c = [0, g, c3, g, c5, c6, c7]; nd = [0, c3, c5, c6, c7]
    w = sp.Matrix(5, 5, lambda i, j: nd[j]**i if i else 1).LUsolve(sp.Matrix([Q(1, i+1) for i in range(5)]))
    b = [w[0], 0, w[1], 0, w[2], w[3], w[4]]
    X = sp.symbols('x52 x53 x54 x62 x63 x64 x72 x73 x74'); a = sp.Symbol('a65')
    A = sp.zeros(7, 7); A[2,1] = c3**2/(2*g); A[3,1] = a42; A[3,2] = a43
    for r in range(3):
        for k in range(3): A[4+r, 1+k] = X[3*r+k]
    A[5,4] = a; A[6,4] = a75; A[6,5] = a76
    C = sp.Matrix(c); had = lambda u, v: u.multiply_elementwise(v)
    B = sp.Matrix([b]); z4 = A[3,1]*g+A[3,2]*c3-g**2/2
    z = sp.Matrix([0, -g**2/2, 0, z4, 0, 0, 0]); u = A*had(C, C)-sp.Matrix([t**3/3 for t in c]); Az = A*z; Ac = A*C
    bA = B*A; dot = lambda r, v: sum(r[i]*v[i] for i in range(7)); bC = [b[i]*c[i] for i in range(7)]
    eq = [Ac[4]-c5**2/2, Ac[5]-c6**2/2, Ac[6]-c7**2/2, dot(b, u), dot(bC, u), dot(b, Az), dot(bC, Az),
          dot(bA, [t**3 for t in c])-Q(1,20), dot(bA, Az), dot(bA, u)]
    eq = [sp.expand(e) for e in eq]
    M, r = sp.linear_eq_to_matrix(eq, X)
    # the determinant is a cubic in a65
    det = sp.interpolate([(Q(k), M.subs(a, k).row_join(r.subs(a, k)).det()) for k in range(4)], a)
    sols = []
    for f, _ in sp.factor_list(det)[1]:
        for root in sp.roots(f, a, filter='Q'):
            S = sp.linsolve([e.subs(a, root) for e in eq], X)
            for v in S:
                if any(x.free_symbols for x in v): continue
                N = A.subs(a, root).subs(dict(zip(X, v)))
                for i in range(7): N[i,0] = c[i]-sum(N[i,1:])
                if all(N[i,j] > 0 for i in range(7) for j in range(i)): sols.append(N)
    assert len(sols) == 1
    return [[sols[0][i,j] for j in range(7)] for i in range(7)], b
if __name__ == '__main__':
    A, b = method()
    D = order_defects(A, b, 5); assert len(D) == 17 and all(d == 0 for _, d in D)
    assert any(d != 0 for _, d in order_defects(A, b, 6))
    for i in range(7): print([str(x) for x in A[i][:i]])
    print('b', [str(x) for x in b])
    c = [sum(r) for r in A]
    rho = max([Q(1)]+[A[l][m]/A[i][m] for m in range(7) for l in range(m+1, 7) for i in range(l+1, 7)])
    print('min a_ij', min(A[i][j] for i in range(7) for j in range(i)), 'rho', rho, float(rho), 'gamma >=', float(1/(4*rho*max(c))))
