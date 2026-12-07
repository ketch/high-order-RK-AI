"""Lemma 4, case (b), by Groebner bases over Q for k = 5, 6 (a check of the hand argument).  Run: python3 check_lemma4.py
Rows r1, s (b-stage), tau (b-stage), w in V_{k+2}:  sA = r1, sD = xi s + th r1, tau A = s + mu r1, tau D = c tau + y s + z r1, wA = tau, wD = c w + (y+1) tau + f s,
f = z + mu - (y+1) mu (commutation); c_w = c_tau forces y = -1.  Unknown moments b_j = nu_j(s), t1 = nu_1(tau), u1 = nu_1(w)."""
import sympy as sp
for k in (5, 6):
    b = sp.symbols('b1:%d' % (k + 2)); xi, th, mu, c, z, t1, u1, v1, v2 = sp.symbols('xi th mu c z t1 u1 v1 v2')
    B = lambda j: b[j-1]; t = lambda j: t1 if j == 1 else B(j-1) + mu*B(j); u = lambda j: u1 if j == 1 else t(j-1); y, f = -1, z + mu
    eq = [(j+1-th)*B(j+1) - xi*B(j) for j in range(1, k+1)] + [(j+1)*t(j+1) - c*t(j) - y*B(j) - z*B(j+1) for j in range(1, k+1)] \
       + [(j+1)*u(j+1) - c*u(j) - f*B(j) for j in range(1, k+1)]
    cnt = cntJ = 0
    for j in range(1, k+1):                      # nu(s) != 0 in degrees <= k: some b_j = 1
        for i in range(1, k+1):                  # nu(s), nu(tau) independent in degrees <= k: some minor with column j is not 0
            if i == j: continue
            E = [sp.expand(e.subs(B(j), 1)) for e in eq + [v1*(B(j)*t(i) - B(i)*t(j)) - 1]]
            gens = [v2, v1] + [x for x in b if x != B(j)] + [t1, u1, mu, z, th, c, xi]
            G = sp.groebner(E + [v2*(c - xi) - 1], *gens, order='grevlex'); cnt += 1     # c != xi, since c = xi forces y = 0
            assert G.exprs == [1], (k, i, j, G.exprs)
    print('k =', k, ': no solution with c != xi, in all', cnt, 'normalizations')
