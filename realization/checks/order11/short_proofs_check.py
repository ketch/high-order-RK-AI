"""Checks for writeup/proof/short_proofs.tex.   python3 short_proofs_check.py
1. all explicit algebra (sympy, exact).  2. Lemmas prefix, Opening, Corollary g, Six stages and the lemma for h != 0 without end column, (a)-(f), on stored methods."""
import sympy as sp, mpmath as mp
from realizations import *
t, c, d, z, T_ = sp.symbols('t c d z T'); I = lambda f: sp.integrate(sp.expand(f), (t, 0, 1)); H = sp.Rational(1, 2)
# --- algebra
assert I(t*t) == sp.Rational(1, 3) and I(sp.integrate(t, t)) == sp.Rational(1, 6)
wt = t*(1-t); p3 = (t-H)*(t**2-t+sp.Rational(1, 7)); p4 = ((t-H)**4-(t-H)**2/6+sp.Rational(1, 336))
assert all(I(wt*p3*t**k) == 0 for k in range(3)) and all(I(wt*p4*t**k) == 0 for k in range(4)) and sp.expand(p3-((t-H)**3-sp.Rational(3, 28)*(t-H))) == 0
assert sp.resultant(sp.expand(p3), sp.expand(p4), t) != 0
sg, th = (1-t)*(t-d), t*(t-c); assert sp.expand(sp.diff(sg**2, t)+4*(1-t)*(t-d)*(t-(1+d)/2)) == 0
# order 8: no c, d at all with (t-c)(t-d)(t-(1+d)/2) = pi_3 (Groebner), and the three cases
eq = sp.Poly(sp.expand((t-c)*(t-d)*(t-(1+d)/2)-p3), t).coeffs(); assert sp.groebner(eq, c, d).exprs == [1]
assert p3.subs(t, sp.Rational(3, 4)) == -sp.Rational(5, 448) and p3.subs(t, 0) != 0
# order 9: (square)
J = lambda f: sp.integrate(sp.expand(f), t)
assert sp.expand(I(sp.diff(sg**2, t)*J(J(sp.diff(th**2, t))))+I(sg**2*th**2)) == 0
refl = lambda f: sp.expand(f.subs({t: 1-t, c: 1-d, d: 1-c, z: 1-z}, simultaneous=True))
assert refl((t-1)*(t-d)**2*(t-c)) == sp.expand(t*(t-c)**2*(t-d)) and refl((t-c)*(t-d)*(t-z)*(t-(1+d)/2)) == sp.expand((t-c)*(t-d)*(t-z)*(t-c/2))
assert I(t**3*(1-t)**3) == sp.Rational(1, 140)
E1 = [I(wt*(t-1)*(t-d)**2*(t-c)*t**k) for k in range(3)]+[I(wt*t*(t-c)**2*(t-d)*t**k) for k in range(3)]; assert sp.groebner(E1, c, d).exprs == [1]
E2 = [I(wt*(t-c)*(t-d)*(t-z)*l*t**k) for k in range(3) for l in (t-(1+d)/2, t-c/2)]; assert sp.groebner(E2, c, d, z).exprs == [1]
a, Z, X, R = sp.symbols('a Z X R'); lam = -(5*a/2+Z)
D = sp.Poly(sp.expand(((T_-a)**2-sp.Rational(1, 4))*(T_-a/2)*(T_-Z)-(T_**4-T_**2/6+sp.Rational(1, 336))-lam*(T_**3-sp.Rational(3, 28)*T_)), T_)
assert D.coeff_monomial(T_**3) == 0 and D.coeff_monomial(T_**4) == 0; S = {X: a**2, R: a*Z/2}; q14 = sp.Rational(1, 4)
assert sp.expand(D.coeff_monomial(T_**2)-(5*R+2*X-q14+sp.Rational(1, 6)).subs(S)) == 0 and sp.expand(D.coeff_monomial(1)-(R*(X-q14)-sp.Rational(1, 336)).subs(S)) == 0
third = -2*X*R-(X/2+2*R)*(X-q14)-sp.Rational(3, 28)*(5*X/2+2*R); assert sp.expand(a*D.coeff_monomial(T_)-third.subs(S)) == 0
Rs = sp.solve(5*R+2*X-q14+sp.Rational(1, 6), R)[0]
A1, A2 = 168*X**2-49*X+3, 231*X**2-68*X+1
assert sp.cancel((R*(X-q14)-sp.Rational(1, 336)).subs(R, Rs)/A1).is_number; print('third equation / (231X^2-68X+1) =', sp.cancel(third.subs(R, Rs)/A2)); assert sp.cancel(third.subs(R, Rs)/A2).is_number
assert sp.expand(168*A2-231*A1) == -105*X-525 and A1.subs(X, -5) == 4448 == 2**5*139
print('algebra of Sections 6, 7: correct')

# --- lemmas on methods
def ann(K, vecs, cols, n):
    """rows on the given stages (0-based list) orthogonal to all vecs: basis"""
    M = [[v[i] for v in vecs]+[K.c(int(i == j)) for j in cols] for i in cols]; m = len(vecs); out = []
    for r in rref(K, M, m)[2]:
        u = [K.c(0)]*n
        for k, j in enumerate(cols): u[j] = r[m+k]
        out.append(u)
    return out
def opening(name, D, shift):
    """shift 1: Lemmas prefix, Opening, Corollary g, Six stages. shift 0: lemma for h != 0 without end column, all indices lowered by one"""
    K, n, e = D.K, D.n, shift; g = 3+e; S = D.spaces(g+1); f = [x['f'] for x in S]
    for r in range(1, g+2): assert ann(K, S[r]['F'], list(range(e, r)), n) == []                       # prefix: (a) / Lemma prefix, also (f) / Six stages at r = g+1 below
    if any(f[j] != j-e for j in range(1, g+1)): print(f'{name}: dims {f}: opening lemma not applicable'); return
    u = {j: ann(K, S[j]['F'], list(range(e, j+1)), n) for j in range(1+e-e, g+1) if j >= 1}
    assert all(len(u[j]) == 1 and not K.zero(u[j][0][j]) for j in u); pw = [D.z]
    for _ in range(g+1): pw.append(D.Dv(pw[-1]))
    x = D.d[g]; assert K.zero(D.d[g-1]-x) and not K.zero(x)                                              # c_4 = c_5 (e=1), d_3 = d_4 (e=0)
    U = u[g][0]; assert all(K.zero(K.red(U[i]*(D.d[i]-x))) for i in range(n)); m0 = dot(K, U, pw[1]); assert not K.zero(m0); s = K.red(x*K.inv(m0))
    assert all(K.zero(K.red(s*dot(K, U, pw[k])-x**k)) for k in range(e, g+1))
    V = u[g-1][0]; w = D.m+1; s = K.red(x**(e+1)*K.inv(K.red((e+w)*dot(K, V, pw[e])))); assert all(K.zero(K.red(s*dot(K, V, pw[k])-x**(k+1)*K.inv(K.c(k+w)))) for k in range(e, g))   # u_3 (u_2): int_0^c f if m = 0
    assert ann(K, S[g+1]['F'], list(range(e, g+2)), n) == [] and f[g+1] >= 5                             # Six stages / (f)
    if e and S[3]['e'] == 6:                                                                              # Corollary g: x in E_3 vanishing on stages 1..5
        R = rref(K, [r[:5]+r for r in S[3]['S']], 5)[2]; assert len(R) >= 1
        for r in R:
            P = r[5+n:]; assert K.zero(P[0]); L = P[3]; assert not K.zero(L)                             # (t^2(t-c)^2)' = 4t^3-6ct^2+2c^2 t
            assert K.zero(K.red(4*P[2]+6*x*L)) and K.zero(K.red(4*P[1]-2*x*x*L))
    print(f'{name}: dims {f}: opening, six-stage statement' + (', corollary g' if e else '')+' confirmed')
def both(name, K, A, b, p, taps=1):
    n = len(b); o = [K.c(1)]*n; cc = matvec(K, A, o); opening(name+' left', Datum(K, A, cc, o, 0), 1); R = Datum(K, flip(A), [K.red(1-x) for x in cc[::-1]], b[::-1], 0)
    f1 = R.spaces(1)[1]['f']; ex = bool(R.exceptional()); assert f1 == 0 or not ex; opening(name+(' reflected' if f1 == 0 else ' rows, h != 0'), R, 1-f1)
    b = matvec(K, T(A), b)                                                                                # the row bA: weight 1-t (m = 1), first relation fails, no end column: tests (a)-(f) with shift m
    k = max(i for i in range(n) if not K.zero(b[i]))+1; R = Datum(K, flip([r[:k] for r in A[:k]]), [K.red(1-x) for x in cc[:k][::-1]], b[:k][::-1], 1)
    assert R.spaces(1)[1]['f'] == 1 and not R.exceptional(); opening(name+' row bA (m=1, type 0)', R, 0)
if __name__ == '__main__':
    from lib import stepanov_mod, exact18_mod
    Q, A, b = stepanov_mod(ROOT+'data/stepanov15_order10.txt'); K = Mod(Q); both('Stepanov (10,15)', K, [[K.c(v) for v in r] for r in A], [K.c(v) for v in b], 10)
    Q, A, b = exact18_mod(ROOT+'analysis/certify18/s18_p11_exact_lob18_k156A.txt'); K = Mod(Q); both('(11,18)', K, [[K.c(v) for v in r] for r in A], [K.c(v) for v in b], 11)  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    for f, s, p, dps, tol in (('search/solutions/s17_p11_zhang_rkresearch.txt', 17, 11, 40, '1e-20'), ('search/solutions/s13_p9_typeA_fixed_mp1500.txt', 13, 9, 200, '1e-60'), ('data/zhang16_order10_A1.txt', 16, 10, 70, '1e-40')):  # data/zhang16_order10_A1.txt removed 2026-12-12; see realization/cleanup/METHODS.md
        mp.mp.dps = dps; A, b = load(ROOT+f, s); both(f.split('/')[-1], MP(tol), A, b, p)
    print('ALL ASSERTIONS PASSED')
