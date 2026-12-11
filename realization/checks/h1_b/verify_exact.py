"""Exact check over Q (sympy) of a failure of Lemma I, independent of the mod-p code of lemi.py.
usage: python3 verify_exact.py BASISFILE      (BASISFILE: one Python list of integer rows, coefficients of t^1..t^(k+1))
Computes W1 = Q_1(W), Lambda, the node polynomial (gcd of all b x b minors of the pencil (T - cR) on Lambda),
L_c and N_c at its rational roots, and the kernel of R on the external direct sum of the N_c.
"""
import sys, itertools, ast
import sympy as sp

def main():
    W = [list(map(sp.Integer, r)) for r in ast.literal_eval(open(sys.argv[1]).read())]
    x = len(W); D = len(W[0]); k = D - 1
    Jm = sp.zeros(D, D); Tm = sp.zeros(D, D)
    for m in range(D - 1):
        Jm[m, m + 1] = sp.Rational(1, m + 2); Tm[m, m + 1] = 1
    Wm = sp.Matrix(W); assert all(Wm[i, D - 1] == 0 for i in range(x))
    JW = Wm * Jm; tW = Wm * Tm
    Q1 = sp.Matrix.vstack(Wm, JW, tW)
    B = Q1.T.columnspace()               # basis of W1 = Q_1(W) (columns, length D)
    Bm = sp.Matrix.hstack(*B)             # D x n
    n = Bm.shape[1]; b = n - x
    assert Wm.rank() == x
    # coordinates: solve Bm a = v
    def coords(M):
        return (Bm.T * Bm).LUsolve(Bm.T * M.T)  # n x rows
    MW = coords(Wm).T; MJ = coords(JW).T; Mt = coords(tW).T   # x x n
    assert (MW * Bm.T - Wm).is_zero_matrix and (MJ * Bm.T - JW).is_zero_matrix and (Mt * Bm.T - tW).is_zero_matrix
    print('k=%d x=%d b=%d n=%d' % (k, x, b, n))
    HJ = sp.Matrix.vstack(Wm, JW).rank() == n
    mono = any(sp.Matrix.vstack(Wm, sp.Matrix([[int(i == a) for i in range(D)]])).rank() == x for a in range(D))
    print('H_J:', HJ, ' monomial in W:', mono)
    Lam = sp.Matrix.hstack(*MJ.nullspace())          # n x b
    assert Lam.shape[1] == b
    c = sp.Symbol('c')
    P = (Mt - c * MW) * Lam                          # x x b
    g = 0
    for rows in itertools.combinations(range(x), b):
        g = sp.gcd(g, sp.expand(P.extract(list(rows), list(range(b))).det()))
    g = sp.factor(g)
    print('node polynomial (gcd of all b x b minors):', g)
    if g == 0:
        print('pencil singular for every c: L_c != 0 at every node; using nodes 0..x+1')
        roots = {sp.Integer(i): 1 for i in range(x + 2)}
    else:
        roots = sp.roots(sp.Poly(g, c))
    Ns = []; info = []
    for r in sorted(roots):
        z = P.subs(c, r).nullspace()
        Lc = sp.Matrix.hstack(*[Lam * v for v in z])
        m = Lc.shape[1]
        top = sp.Matrix.hstack(Mt - r * MW, sp.zeros(x, m))
        bot = sp.Matrix.hstack(MJ, -MW * Lc)
        nn = sp.Matrix.vstack(top, bot).nullspace()
        Nc = sp.Matrix.hstack(*[v[:n, :] for v in nn])
        Ncb = Nc.columnspace()
        info.append((r, m, len(Ncb)))
        Ns += Ncb
    print('nodes c, dim L_c, dim N_c:', info)
    Nall = sp.Matrix.hstack(*Ns)
    print('sum dim N_c =', Nall.shape[1], ' rank in W1* =', Nall.rank(), ' rank of R on the sum =', (MW * Nall).rank())
    ker = (MW * Nall).nullspace()
    for v in ker[:3]:
        h = Nall * v
        print('kernel element: coefficients per N_c block', list(v), ' -> functional h on W1 (coords) nonzero:', not h.is_zero_matrix)
        # h kills W; its values on JW and tW
        print('   h on W:', list((MW * h).T), ' S h = h(J.)|W:', list((MJ * h).T), ' T h:', list((Mt * h).T))

if __name__ == '__main__':
    main()
