"""Q1: special q, dim(V+JV+tV), the rank-<=4 condition of the five t^2P polynomials (N5 Sec. 5: g1a, g2a, g3a).
Own code; exact over Q (sympy)."""
import sympy as sp
from lib import t, J, mat, Q2, qI, qII, check_K, K

k, w, y = sp.symbols('k w y')
print('K: B(V6,K)=0, K\'(0)=1, roots of K/t symmetric about 1/2:', check_K())

# ---- dim Q_2(q) ----
for name, q in [('I', qI()), ('II', qII(k))]:
    M = mat(Q2(q), 1, 6)
    d = sp.factor(M.det())
    print(f'det Q_2(q) [{name}] =', d)
    if name == 'I':
        ns = M.T.nullspace()
        assert len(ns) == 1
        print('  relation (coefficients of q,tq,t^2q,Jq,tJq,J^2q):', list(ns[0].T))

# relation at the cubic for II: work in Q(k)/(cubic)
cub = 18*k**3 - 39*k**2 + 25*k - 3
M = mat(Q2(qII(k)), 1, 6)
# kernel of M^T over Q(k) restricted to cubic: compute adjugate-free via nullspace mod cubic
# use the 5 x 5 minors: kernel vector = signed minors of a 5x6 submatrix of M^T (rows = monomials)
MT = M.T  # 6 x 6, columns = generators
# delete one monomial row, take cofactors
for drop in range(6):
    sub = MT[[i for i in range(6) if i != drop], :]
    vec = [(-1)**j * sub[:, [c for c in range(6) if c != j]].det() for j in range(6)]
    vec = [sp.rem(sp.expand(v), cub, k) for v in vec]
    if any(v != 0 for v in vec):
        break
# check vec is a kernel vector modulo the cubic
chk = [sp.rem(sp.expand(sum(MT[i, j]*vec[j] for j in range(6))), cub, k) for i in range(6)]
assert all(c == 0 for c in chk), chk
print('II at the cubic: relation vector (mod cubic) found; q-coefficient poly a0+a1 t+a2 t^2, Jq coeff b0+b1 t, J^2q coeff g')
a0, a1, a2, b0, b1, g = vec
print('  a0 =', a0)
print('  a1, a2 =', a1, a2)
# In the form t(t-eta) q = (al t + be) Jq + ga J^2 q: need a0 = 0, a2 != 0; eta = -a1/a2, al = -b1/a2, be = -b0/a2
def nz_mod(e):
    e = sp.rem(sp.expand(sp.numer(sp.together(e))), cub, k)
    return e != 0 and sp.gcd(sp.Poly(e, k), sp.Poly(cub, k)).degree() == 0

print('  a2 invertible mod cubic:', nz_mod(a2))
# eta, be, al*eta+be nonzero mod cubic (cubic irreducible over Q?)
print('  cubic irreducible over Q:', sp.Poly(cub, k).is_irreducible)
for nm, e in [('b0 (be*(-a2))', b0), ('a1 (eta*(-a2))', a1), ('al*eta+be numerator: b1*a1/a2 - b0', b1*a1 - b0*a2)]:
    print('  ', nm, 'nonzero mod cubic:', nz_mod(e))

# opening I relation as t(t-eta)q = (al t+be)Jq + ga J^2q
MI = mat(Q2(qI()), 1, 6)
v = MI.T.nullspace()[0]
a0, a1, a2, b0, b1, g = list(v)
print('I relation: a0 =', a0, ' eta =', -a1/a2, ' al =', -b1/a2, ' be =', -b0/a2, ' ga =', -g/a2,
      ' al*eta+be =', (-b1/a2)*(-a1/a2) + (-b0/a2))

# ---- dim(V+JV+tV) for II, V = <Jq,(t-y)q>: generators a, b, Ja, ta, tb (Jb = ta - Ja - y a) ----
q = qII(k)
a = J(q); b = sp.expand((t - y)*q)
assert sp.expand(J(b) - (t*a - J(a) - y*a)) == 0
M5 = mat([a, b, J(a), t*a, t*b], 1, 6)
# 5x5 minors; gcd
mins = []
for drop in range(6):
    mins.append(sp.factor(M5[:, [c for c in range(6) if c != drop]].det()))
G = mins[0]
for m in mins[1:]:
    G = sp.gcd(G, m)
print('II: gcd of 5x5 minors of [a,b,Ja,ta,tb] =', sp.factor(G))
# also for opening I and D (q for d_4=4), general y
for name, qq in [('I', qI()), ('D', sp.expand(t*(t-1)*(5*t**2-5*t+1)))]:
    a = J(qq); b = sp.expand((t - y)*qq)
    M5 = mat([a, b, J(a), t*a, t*b], 1, 6)
    G = None
    for drop in range(6):
        m = sp.factor(M5[:, [c for c in range(6) if c != drop]].det())
        G = m if G is None else sp.gcd(G, m)
    print(f'{name}: gcd of 5x5 minors of [a,b,Ja,ta,tb] =', sp.factor(G))

# ---- g3a: rank of [J^2q, tJ^2q, J^3q, (t-w)Jq, t(t-w)Jq] on t^2..t^7 ----
def five(qq):
    a = J(qq)
    return [J(a), t*J(a), J(J(a)), sp.expand((t - w)*a), sp.expand(t*(t - w)*a)]

for name, qq in [('I', qI()), ('II', qII(k)), ('D', sp.expand(t*(t-1)*(5*t**2-5*t+1)))]:
    M = mat(five(qq), 2, 7)
    mins = [sp.factor(M[:, [c for c in range(6) if c != drop]].det()) for drop in range(6)]
    G = mins[0]
    for m in mins[1:]:
        G = sp.gcd(G, m)
    print(f'g3a {name}: gcd of the six 5x5 minors =', sp.factor(G))
    if name == 'II':
        # common zeros: Groebner basis of the minors in (k,w)
        GB = sp.groebner([sp.expand(m) for m in mins if m != 0], w, k, order='lex')
        print('   Groebner basis (lex w>k):')
        for gg in GB.exprs:
            print('     ', sp.factor(gg))
