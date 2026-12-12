"""Own recomputation of README Section 8: the endpoint shape, the curve P_m(b,k), and the {0,1} node pair."""
import sympy as S, itertools as it, sys
from polyops import *
b, c, k, u = S.symbols('b c k u')

def Fshape(m, bb):
    F = {m: S.Integer(1)}
    for i in range(m, 5):
        F[i+1] = S.expand(F[i]*S.Integer(i-5)*(i+8-bb)/((i+1)*(i+1-m)))
    return F

def phys(F, kk):
    return {i: S.expand(kk**(5-i)*Fi) for i, Fi in F.items()}

# the column identity t(t-k)f = (a+bt)Jf + dJ^2f with a=-k(m+1), d=7(6-b)
for m in ((1, 2) if __name__ == "__main__" else ()):
    f = phys(Fshape(m, b), k)
    lhs = mul({2: 1, 1: -k}, f)
    rhs = add(mul({0: -k*(m+1), 1: b}, J(f)), scal(7*(6-b), J(J(f))))
    assert all(S.expand(cc) == 0 for cc in add(lhs, scal(-1, rhs)).values())
if __name__ == "__main__": print("[X] endpoint shape satisfies t(t-k)f = (a+bt)Jf + dJ^2f for m=1,2")

# P_m: determinant of the five rows (a,d)
for m in ((1, 2) if __name__ == "__main__" else ()):
    f = phys(Fshape(m, b), k)
    rows = []
    for (a, d) in [(0, 1), (1, 1), (0, 2), (1, 2), (0, 3)]:
        h = f
        for _ in range(d): h = J(h)
        h = T(h, a)
        rows.append([S.expand(B(h, mono(j))) for j in range(1, 6)])
    det = S.factor(S.Matrix(rows).det())
    fl = S.factor_list(det)
    print("[X] m=%d: determinant factors (degree in b, degree in k, multiplicity):" % m,
          [(S.degree(p, b), S.degree(p, k), e) for p, e in fl[1]])
    big = [p for p, e in fl[1] if S.degree(p, k) > 1 and S.degree(p, b) > 0]
    for p in big:
        P = S.Poly(p, b, k)
        print("    P_%d: total degree %d, degree in k %d, leading coefficient in k %s" % (
            m, P.total_degree(), S.degree(p, k), S.LC(S.Poly(p, k))))
    F5 = Fshape(m, b)[5]
    print("    F_5 =", S.factor(F5))

# {0,1} pair: both ends endpoint shape with k=1, independent parameters b (left), c (right).
def six(f, g):
    out = []
    for (a, d) in [(0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3)]:
        h = f
        for _ in range(d): h = J(h)
        out.append(S.expand(B(T(h, a), g)))
    return out
if __name__ == "__main__":
  for (m1, m2) in [(1, 1), (1, 2), (2, 2)]:
      f = phys(Fshape(m1, b), 1); g = phys(Fshape(m2, c), 1)
      eqs = [S.numer(S.together(e)) for e in six(f, g)]
      m0 = B(f, g); m1_ = B(T(f), g)
      Tm = S.expand(m1_*(m0-m1_))
      G = S.groebner(eqs + [u*S.numer(S.together(Tm))-1], u, b, c, order='grevlex')
      G0 = S.groebner(eqs, b, c, order='lex')
      print("[X] {0,1} pair valuations (%d,%d): 1 in <six moments, uT-1>: %s; zeros without uT-1 (lex basis tail): %s" % (
          m1, m2, G.exprs == [1], [S.factor(e) for e in G0.exprs[-2:]]))
      sys.stdout.flush()
