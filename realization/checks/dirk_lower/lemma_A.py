"""Lemma A of ../../dirk/lower/NOTES.md for M = 1, 2, 3 (rows r_3, r_4, r_5), computer algebra over Q (sympy), independent of the hand proof where stated.
Notation: T = j - sigma, v_j = nu_j(r), rA = ka r + mu X^0, rD' = la r + sum B'_t X^t, e = (sigma+1) ka - la, ka, mu, B, xi unknown.  Run: python3 lemma_A.py"""
from sympy import symbols, prod, expand, Poly, groebner, factorial, Rational, solve, cancel, together, numer, Symbol
T, ka, e, mu, xi, g, s, u, w = symbols('T ka e mu xi g s u w')
for M in (1, 2, 3):
    B = symbols('B0:%d' % (M+1))                                             # B_0 = B'_0 - (sigma+1) mu, B_t = xi^t B'_t
    Pi = lambda T: prod([T+i for i in range(M)]); N = lambda T: (B[0]-mu*T)*Pi(T) + sum(B[t]*prod([T+i for i in range(t, M)]) for t in range(1, M+1))
    six = lambda T: xi*N(T+1)*(ka*T+e) - (ka*N(T) + mu*Pi(T)*(ka*T+e))*(T+M)*(ka*T+ka+e)
    # (a) elimination of v_{j+1}, with X_{j+t} = xi^t X_j/(T(T+1)..(T+t-1)), sg = sigma and B' as symbols
    sg = symbols('sg'); Bp = [B[0]+(sg+1)*mu] + [B[t]/xi**t for t in range(1, M+1)]; la = (sg+1)*ka - e; j = T+sg
    X = lambda t: xi**t/prod([T+i for i in range(t)])
    assert cancel(((j+1)*(ka*g+mu) - la*g - sum(Bp[t]*X(t) for t in range(M+1)))*Pi(T) - ((ka*T+e)*Pi(T)*g - N(T))) == 0
    # (b) (6) follows from (5) at T and T+1: solve both for B_0, B_1 and insert
    g1 = T*(ka*g+mu)/xi; S = solve([(ka*T+e)*Pi(T)*g - N(T), (ka*T+ka+e)*Pi(T+1)*g1 - N(T+1)], B[:2], dict=True)[0]; assert cancel(together(six(T).subs(S))) == 0
    # (c) (6) as an identity in T (degree <= M+2)
    P = Poly(expand(six(T)), T); assert P.degree() <= M+2; co = P.all_coeffs()
    for x in (mu,) + B: assert groebner(co + [ka*s-1, xi*u-1, x*w-1], w, s, u, *B, mu, e, ka, xi, order='grevlex').exprs == [1], (M, x)       # ka != 0 forces mu = B_t = 0
    # (d) ka = 0: xi N = e mu (T-1) Pi as an identity; mu = 0 gives B = 0, mu = 1 gives e = -xi, B_0 = mu, B_t = 0
    co = Poly(expand(xi*N(T) - e*mu*(T-1)*Pi(T)), T).all_coeffs(); G = groebner([c.subs(mu, 1) for c in co] + [xi*u-1], u, *B, e, xi, order='lex')
    assert all(G.contains(q) for q in [e+xi, B[0]-1] + list(B[1:])); G = groebner([c.subs(mu, 0) for c in co] + [xi*u-1], u, *B, e, xi, order='lex'); assert all(G.contains(q) for q in B)
    # (e) zeros: X_j = 0 for j <= sigma, X_{sigma+1+i} = xi^i/i!.  (6) at T = -t, 0 <= t <= M, follows from the relations for v at j = sigma-t and j+1
    b = [0]*(M+1); b[0] = symbols('bp0'); b[1:] = symbols('bp1:%d' % (M+1)); sub = {B[t]: xi**t*b[t] for t in range(1, M+1)}; v = symbols('v')
    psi = lambda t: sum(b[i]*xi**(i-t-1)/factorial(i-t-1) for i in range(t+1, M+1))
    for t in range(M+1):
        # relations: (e - ka t) v = psi_t - (j+1) mu*0 ; v_{j+1} = ka v (+ mu X_j = 0); at j+1: (e - ka(t-1)) ka v = psi_{t-1} for t >= 1; for t = 0: (ka+e) ka v = N(1)/Pi(1)
        rel = [(e-ka*t)*v - psi(t), (e-ka*(t-1))*ka*v - psi(t-1) if t else ((ka+e)*ka*v*Pi(1) - N(1)).subs(sub)]
        G = groebner([expand(r) for r in rel], v, *b[::-1], B[0], mu, e, ka, xi, order='grevlex') if any(r != 0 for r in rel) else None
        assert G.contains(expand(six(-t).subs(sub))), (M, t)
    print('M =', M, 'verified', flush=True)
print('all assertions hold')
