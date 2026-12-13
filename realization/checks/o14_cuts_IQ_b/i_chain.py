"""From the physical prefix conditions of an ordinary II-beta F2 end to the three forms in (node G, scale c), as exact
polynomial identities over Q (no division).

Physical system Sigma (interior/end_checks/README.md, "One univariate opposite-prefix test"), unknowns
S_1..S_7 (stage-eleven moments), G (double stage-10/11 node), c, Y, X (stage-4, stage-6, stage-8/9 nodes):
  e(t) = (t-c)(t-Y)(t-X) = sum_k e_k t^k,  h = t(t-c/2) e(t) = (t-X) q,  q = t(t-c)(t-c/2)(t-Y),
  (K_i) H(t^(1+i) e) = 0, i = 0, 1, 2         [H = kappa N, N((t-X) r) = nu (r(Y) - alpha r(c)), r = t^(1+i)(t-c)(t-Y)]
  (S9)  S(J^2 h) = 0                          [h in U_5(9), J^2 h in U_7(11)]
  (H9)  H(J h) = 0                            [J h vanishes through stage 9 and N kills it]
Claims checked [X]:
  (1) P_G(c) = sum_{s<3} alpha_s K_s          (explicit cofactors, Cramer with the row (1, c, c^2, c^3))
  (2) P_G(t) - p_3 e(t) = sum_{s<3} w_s(t) K_s (adjugate of [Hk; (0,0,0,1)])
  (3) D - c E = 2 p_3 S(J^2 h) + sum_s K_s * 2 S(J^2(t(t-c/2) w_s))
      U - c V = 2 p_3 H(J h)   + sum_s K_s * 2 H(J (t(t-c/2) w_s))
  (4) F = (D - cE) V - E (U - cV);  B - E^3 P_G(c) is a multiple of D - cE  (in abstract D, E, c, p).
Also: the Hankel kernel rows follow from the chart moments of a2lib (normalized c = 1): N_{j+1} - x N_j is a
multiple of F7_j = k^j - k^3(6k^2-15k+10) (the stage-seven moments), checked symbolically.
"""
import time
import sympy as sp
from lib import t, Ssym, G, c, Y, X, Jt, Sfun, Hfun, hankel3x4, cofactor_cubic, DEUV

T0 = time.time()
S = Ssym
e_poly = sp.expand((t - c) * (t - Y) * (t - X))
e = [e_poly.coeff(t, k) for k in range(4)]
h = sp.expand(t * (t - c / 2) * e_poly)
q = t * (t - c) * (t - c / 2) * (t - Y)
assert sp.expand(h - (t - X) * q) == 0
Hk = hankel3x4(S)
K = [sp.expand(sum(Hk[i, j] * e[j] for j in range(4))) for i in range(3)]
print('[X] K_i = (Hk e)_i equals H(t^(1+i) e(t)):',
      all(sp.expand(K[i] - Hfun(t ** (1 + i) * e_poly, S)) == 0 for i in range(3)))
S9 = Sfun(Jt(Jt(h)), S)
H9 = Hfun(Jt(h), S)
p = cofactor_cubic(S)
print('[X] Hk p = 0 identically (p is the signed cofactor vector):',
      all(sp.expand(sum(Hk[i, j] * p[j] for j in range(4))) == 0 for i in range(3)))

# (1)
vc = sp.Matrix([[1, c, c ** 2, c ** 3]])
Mv = Hk.col_join(vc)
adj = Mv.adjugate(method='berkowitz')
PGc = sp.expand(sum(p[j] * c ** j for j in range(4)))
rhs = sp.expand(-sum(adj[3, s] * K[s] for s in range(3)))
print('[X] (1) P_G(c) = -sum_s adj([Hk;v_c])[3,s] K_s:', sp.expand(PGc - rhs) == 0)

# (2)
vu = sp.Matrix([[0, 0, 0, 1]])
Mu = Hk.col_join(vu)
adju = Mu.adjugate(method='berkowitz')
w = [sp.expand(sum(adju[k, s] * t ** k for k in range(4))) for s in range(3)]
P_t = sum(p[k] * t ** k for k in range(4))
ok2 = sp.expand(P_t - p[3] * e_poly - sum(w[s] * K[s] for s in range(3))) == 0
print('[X] (2) P_G(t) - p_3 e(t) = sum_s w_s(t) K_s:', ok2)

# (3)
(D, E, U, V), _ = DEUV(S, G, p)
lhs1 = sp.expand(D - c * E)
rhs1 = sp.expand(2 * p[3] * S9 + sum(K[s] * 2 * Sfun(Jt(Jt(t * (t - c / 2) * w[s])), S) for s in range(3)))
print('[X] (3a) D - cE = 2 p_3 S(J^2 h) + sum_s K_s 2 S(J^2(t(t-c/2)w_s)):', sp.expand(lhs1 - rhs1) == 0)
lhs2 = sp.expand(U - c * V)
rhs2 = sp.expand(2 * p[3] * H9 + sum(K[s] * 2 * Hfun(Jt(t * (t - c / 2) * w[s]), S) for s in range(3)))
print('[X] (3b) U - cV = 2 p_3 H(J h) + sum_s K_s 2 H(J(t(t-c/2)w_s)):', sp.expand(lhs2 - rhs2) == 0)

# (4) abstract identities
Da, Ea, Ua, Va, ca = sp.symbols('Da Ea Ua Va ca')
pa = sp.symbols('pa0:4')
print('[X] (4a) D V - E U = (D - cE) V - E (U - cV):',
      sp.expand(Da * Va - Ea * Ua - ((Da - ca * Ea) * Va - Ea * (Ua - ca * Va))) == 0)
Bh = sum(pa[i] * Da ** i * Ea ** (3 - i) for i in range(4))
qq, rr = sp.div(sp.expand(Bh - Ea ** 3 * sum(pa[i] * ca ** i for i in range(4))), Da - ca * Ea, Da)
print('[X] (4b) B - E^3 P_G(c) is divisible by D - cE:', rr == 0)

# degrees of the circuit in G (prescribed degrees 3, 3, 7, 12)
F = sp.expand(D * V - E * U)
print('[X] degrees in G: p_j', [sp.degree(z, G) for z in p], '; D, E, U, V', [sp.degree(z, G) for z in (D, E, U, V)],
      '; F', sp.degree(F, G), '; total degrees in S of D, E, U, V:',
      [sp.Poly(z, *S).total_degree() for z in (D, E, U, V)])

# Hankel rows from the chart moments (a2lib, normalized units c = 1, Y = k, X = x): N_j = u A_j + v P_j
k_, x_, u_, v_ = sp.symbols('k x u v')
F7 = {j: k_ ** j - k_ ** 3 * (6 * k_ ** 2 - 15 * k_ + 10) for j in range(1, 7)}
A_ = {1: sp.Integer(1)}
P_ = {1: sp.Integer(0)}
for j in range(1, 7):
    A_[j + 1] = sp.expand(x_ * A_[j])
    P_[j + 1] = sp.expand(x_ * P_[j] + F7[j])
N = {j: u_ * A_[j] + v_ * P_[j] for j in range(1, 8)}
ok5 = all(sp.expand(N[j + 1] - x_ * N[j] - v_ * F7[j]) == 0 for j in range(1, 6))
eN = sp.expand((t - 1) * (t - k_) * (t - x_))
def Nfun(poly):
    cl = [sp.expand(poly).coeff(t, j) for j in range(1, 7)]
    assert sp.expand(poly).coeff(t, 0) == 0 and sp.degree(poly, t) <= 6
    return sp.expand(sum(cl[j - 1] * N[j] for j in range(1, 7)))
ok6 = all(Nfun(t ** (1 + i) * eN) == 0 for i in range(3))
print('[X] chart moments: N_{j+1} - x N_j = v F7_j (j = 1..5) and N(t^(1+i)(t-1)(t-k)(t-x)) = 0 (i = 0, 1, 2):',
      ok5, ok6)
print('[X] alpha in physical units: F7_j(c=1) = Y^j - alpha c^j with alpha = (Y/c)^3 (6 (Y/c)^2 - 15 Y/c + 10)')
print('time %.1f s' % (time.time() - T0))
