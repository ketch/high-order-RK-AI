"""Own recomputation of README Section 7: rank of Q_2(f), the rank-five shapes and their partner kernels."""
import sympy as S, itertools as it
from polyops import *
r, x, v, w = S.symbols('r x v w')

def cols(ps, lo=1, hi=7):
    return S.Matrix([[p.get(i, 0) for p in ps] for i in range(lo, hi+1)])

# beta = 0 branch: f = t + v t^5; six-row minors of [f,Jf,t^2f,tJf,tf,K]
f = {1: S.Integer(1), 5: v}
assert S.expand(cols([T(f, 2), T(J(f)), J(J(f))]).rank()) == 2   # the dependence exists
M = cols([f, J(f), T(f, 2), T(J(f)), T(f), K])
g = 0
for rows in it.combinations(range(7), 6):
    g = S.gcd(g, S.expand(M.extract(list(rows), list(range(6))).det()))
print("[X] f=t+v t^5: gcd of six-row minors", S.factor(g))

# recurrence family
F = {1: S.Integer(1)}
for i in range(1, 5):
    F[i+1] = S.expand(F[i]*(5-i)*(1+(i-1)*r)/(2*i*(i+1)))
Kx = {j: c*x**(j-1) for j, c in K.items()}
basis = [F, J(F), T(F, 2), T(J(F)), J(J(F))]
Bm = cols(basis)
d5 = S.factor(Bm[:5, :].det())
print("[X] det of first five coefficient rows of F,JF,t^2F,tJF,J^2F:", d5)
# check the relation tF - 2JF in span of t^2F,tJF,J^2F (i.e. rank of Q_2(F) <= 5)
print("[X] rank of [F,tF,t^2F,JF,tJF,J^2F] at r=1/3 (generic):", cols([F, T(F), T(F, 2), J(F), T(J(F)), J(J(F))]).subs(r, S.Rational(1, 3)).rank())
A = Bm.row_join(cols([Kx]))
m6 = S.factor(S.numer(S.together(A.extract([0, 1, 2, 3, 4, 5], list(range(6))).det())))
m7 = S.factor(S.numer(S.together(A.extract([0, 1, 2, 3, 4, 6], list(range(6))).det())))
G = S.groebner([m6, m7], x, r, order='lex')
print("[X] Groebner basis (lex x>r) of the two augmented minors: last element factors", S.factor(G.exprs[-1]))
for r0 in [1, -1, S.Rational(1, 2), S.Rational(-1, 2)] + [S.Rational(1, d) for d in range(7, 12)]:
    gx = S.gcd(S.expand(m6.subs(r, r0)), S.expand(m7.subs(r, r0)))
    Fr = [F[i].subs(r, r0) for i in range(1, 6)]
    print("    r=%s: F=%s gcd in x: %s" % (r0, Fr, S.factor(gx)))
# the five shapes and partner kernels
for d in range(7, 12):
    rv, xv = S.Rational(1, d), S.Rational(-1, 2*d)
    Fd = {i: c.subs(r, rv) for i, c in F.items()}
    s = 1/xv
    f = {i: Fd[i]*s**(i-1) for i in Fd}
    # check K in Q_2(f)
    Q2 = cols([f, T(f), T(f, 2), J(f), T(J(f)), J(J(f))])
    assert Q2.rank() == 5 and Q2.row_join(cols([K])).rank() == 5
    # A1 six moments
    hs = [J(f), T(J(f)), T(J(f), 2), J(J(f)), T(J(J(f))), J(J(J(f)))]
    M = S.Matrix([[B(h, mono(j)) for j in range(1, 6)] for h in hs])
    ker = M.nullspace()
    supp1 = sorted({j+1 for kv in ker for j in range(5) if kv[j] != 0})
    # A2 eight moments
    hs2 = [mul(lin(w), f), mul(lin(w), T(f)), mul(lin(w), J(f)), mul(lin(w), T(f, 2)), mul(lin(w), T(J(f))), J(J(f)), T(J(J(f))), J(J(J(f)))]
    M2 = S.Matrix([[S.expand(B(h, mono(j))) for j in range(1, 6)] for h in hs2])
    zc = [j+1 for j in range(5) if all(M2[i, j] == 0 for i in range(8))]
    others = [j for j in range(5) if j+1 not in zc]
    gg = 0
    for rows in it.combinations(range(8), 4):
        gg = S.gcd(gg, S.expand(M2.extract(list(rows), others).det()))
    print("[X] d=%d f=%s K in Q_2(f); A1 kernel dim %d supported on exponents %s; A2 zero columns %s, gcd of 4-row minors %s" % (
        d, [f[i] for i in range(1, 6)], len(ker), supp1, zc, S.factor(gg)))
