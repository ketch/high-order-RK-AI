"""Symbolic rederivation of the round-8 'remaining 32 branches at zero' (README section) [X].

Check A of ChatGPT's round 8 (order 14, 24 stages, II-beta / II-beta).

1. The primitive moments of the round-7 README (F_j, a_j, b_j, L, n_j = a_j Lb - b_j La) at X = kY:
   n_j = 5 k^(j+1-max(0,j-4)) a_j(k,Y) with the README limits a_j(0,Y); and proportionality to the
   moments of input.py (iib file, entries 17-22).
2. The six scalar rows  j c D M_{j-1} - (j+1) M_j - beta U_j = 0  (U_j = c^j n_j, M_j = j cT U_{j-1} + (s-2-j) U_j,
   M_0 = cT G.U + (s-2) U_0 + B.U, U_0 = A.U; the form checked in exact.cpp and in round-7 check A) under
   z = ck, k = r z^3, X = kY, D = kd, T = kt, divided by 5k and by z^j (rows 1-4) or z^j/k^(j-4) (rows 5, 6):
   regular at z = 0, with the README's central equations; s = 14, beta = -42.
3. The resultant 9216 Y^12 (11Y^2-21Y+9)^2 phi16(Y); phi16 irreducible over Q, phi16(2) != 0, phi16(1) != 0.
4. The cubic pure-direction factor delta = 5k(2-Y) + O(k^2); the high (rows 4-6) pivot in the scaled variables.
usage: python3 origin_derive.py IIB_INPUT
"""
import sys
import sympy as S
from fractions import Fraction as Fr

k, X, Y, z, r, d, t, s, be, H = S.symbols('k X Y z r d t s beta H')
q = 6*k**2 - 15*k + 10

def moments(kk, XX):
    Fj = [None] + [S.cancel((kk**(j-1) - kk**2*q.subs(k, kk))/(kk - 1)) for j in range(1, 7)]
    a = [None, S.Integer(1)]; b = [None, S.Integer(0)]
    for j in range(1, 6):
        a.append(S.expand(XX*a[j])); b.append(S.expand(XX*b[j] + Fj[j]))
    L = lambda v: 4*v[6] - (9 + 6*kk)*v[5] + (5 + 15*kk)*v[4] - 10*kk*v[3]
    La, Lb = L(a), L(b)
    return [None] + [S.expand(a[j]*Lb - b[j]*La) for j in range(1, 7)]

n = moments(k, X)
# 1a. compare with input.py moments
tok = open(sys.argv[1]).read().split(); pos = 0; polys = []
for _ in range(30):
    m = int(tok[pos]); pos += 1; terms = []
    for _ in range(m):
        i, j, a1, b1 = (int(x) for x in tok[pos:pos+4]); pos += 4
        terms.append(S.Rational(a1, b1)*k**i*X**j)
    polys.append(S.Add(*terms))
ratios = [S.cancel(polys[16 + j]/n[j]) for j in range(1, 7)]
print('input.py moments / README moments:', ratios[0], ' all equal:', all(S.simplify(x - ratios[0]) == 0 for x in ratios))

# 1b. expansion at X = kY
alim = [None, 1 + Y - Y**2, Y*(1 - Y), -Y**2, (18 - 10*Y)*Y**2, (20 - 10*Y)*Y**2, (20 - 10*Y)*Y**2]
aj = [None]
for j in range(1, 7):
    e = j + 1 - max(0, j - 4)
    v = S.expand(n[j].subs(X, k*Y))
    lowest = min(S.Poly(v, k).monoms())[0]
    aa = S.expand(v / (5*k**e))
    assert S.Poly(v, k).monoms()[-1][0] >= e, j
    a0 = S.expand(aa.subs(k, 0))
    print('j=%d: lowest k-power %d (claimed %d), a_j(0,Y) = %s, matches README: %s' % (j, lowest, e, S.factor(a0), S.expand(a0 - alim[j]) == 0))
    aj.append(aa)

# 2. rows
A = [None, 54, -675, 3300, -7425, 7722, -3003]
B = [None, -54, 1350, -9900, 29700, -38610, 18018]
G = [None, 1566, -26550, 148500, -362340, 398970, -162162]
ksub = r*z**3
c = z/ksub
D = ksub*d; T = ksub*t
nn = [None] + [S.expand(5*ksub**(j + 1 - max(0, j - 4))*aj[j].subs(k, ksub)) for j in range(1, 7)]
U = [None] + [c**j*nn[j] for j in range(1, 7)]
U[0] = sum(A[j]*U[j] for j in range(1, 7))
M = [c*T*sum(G[j]*U[j] for j in range(1, 7)) + (s - 2)*U[0] + sum(B[j]*U[j] for j in range(1, 7))]
for j in range(1, 7):
    M.append(j*c*T*U[j-1] + (s - 2 - j)*U[j])
rows = []
for j in range(1, 7):
    row = j*c*D*M[j-1] - (j + 1)*M[j] - be*U[j]
    scale = 5*ksub*(z**j if j <= 4 else z**j/ksub**(j - 4))
    rr = S.cancel(row/scale)
    num, den = S.fraction(rr)
    rows.append((num, den))
    print('row %d: denominator %s' % (j, S.factor(den)))
# central values: z -> 0 (denominators are powers of r only)
cen = [S.expand(S.cancel(nm/dn).subs(z, 0)) for nm, dn in rows]
a = [None] + [S.expand(aj[j].subs(k, 0)) for j in range(1, 7)]
Hval = -3003*a[6]/r**2
print('row 6 central:', S.factor(cen[5]))
print('row 5 central:', S.factor(cen[4]))
sol = S.solve([cen[4], cen[5]], [s, be], dict=True)
print('s, beta from rows 5,6:', sol)
assert sol == [{s: 14, be: -42}]
low = [S.factor(S.expand(cen[j].subs({s: 14, be: -42}))) for j in range(4)]
# README central equations with a_0 = H
aR = [H] + [alim[j] for j in range(1, 5)]
readme = [(6*d - 2*t)*H + 20*aR[1]] + [j*(j-1)*d*t*aR[j-2] + j*((13 - j)*d - (j + 1)*t)*aR[j-1] + (j - 5)*(j - 6)*aR[j] for j in range(2, 5)]
for j in range(4):
    diff = S.simplify(low[j].subs(r, S.sqrt(-3003*a[6]/H)) - readme[j])
    print('row %d central equals README equation (H = -3003 a_6/r^2):' % (j + 1), diff == 0)

# 3. resultant
Tsol = S.solve(readme[2], t)[0]
H0 = S.solve(readme[0], H)[0].subs(t, Tsol)
P, Q = [S.cancel(e.subs(H, H0).subs(t, Tsol)).as_numer_denom()[0] for e in (readme[1], readme[3])]
Ures = S.factor(S.resultant(P, Q, d))
print('resultant:', str(Ures)[:200])
fl = S.factor_list(Ures)
phi = [v for v, m in fl[1] if S.degree(v, Y) == 16]
assert len(phi) == 1
phi = phi[0]
print('factor list degrees/mults:', [(S.degree(v, Y), m) for v, m in fl[1]], 'content', fl[0])
print('phi16 irreducible over Q:', S.Poly(phi, Y).is_irreducible, ' phi16(2) =', phi.subs(Y, 2), ' phi16(1) =', phi.subs(Y, 1))

# 4. delta and the high pivot
delta = 6*k*X**2 - 15*k*X + 10*k - 4*X**3 + 9*X**2 - 5*X
print('delta at X = kY:', S.factor(S.expand(delta.subs(X, k*Y))))
# high pivot: rows 4-6 linear in (T, s, beta) given D, in physical form; scaled determinant at the centre
Ts, ss, bs = S.symbols('Ts ss bs')
U2 = U[:]
M2 = [c*Ts*sum(G[j]*U[j] for j in range(1, 7)) + (ss - 2)*U[0] + sum(B[j]*U[j] for j in range(1, 7))]
for j in range(1, 7):
    M2.append(j*c*Ts*U[j-1] + (ss - 2 - j)*U[j])
Jrows = []
for j in (4, 5, 6):
    row = S.expand(j*c*D*M2[j-1] - (j + 1)*M2[j] - bs*U[j])
    scale = 5*ksub*(z**j if j <= 4 else z**j/ksub**(j - 4))
    Jrows.append([S.cancel(S.diff(row, v)/scale) for v in (Ts, ss, bs)])
Jm = S.Matrix(Jrows)
detJ = S.cancel(Jm.det())
# T is scaled: T = k t, so dT = k dt; report the determinant per unit of t, divided by its z-power
lead = S.factor(S.limit(S.cancel(detJ*ksub/z**S.Poly(S.numer(S.cancel(detJ*ksub)), z).monoms()[-1][0]), z, 0))
print('high pivot det (per dt), lowest z-power', S.Poly(S.numer(S.cancel(detJ*ksub)), z).monoms()[-1][0], 'leading coefficient:', lead)
print('compare with (12 d a_2 - 20 a_3) * a_5 * a_6 / r^2 :', S.factor(S.cancel(lead/((12*d*a[2] - 20*a[3])*a[5]*a[6]/r**2))))
