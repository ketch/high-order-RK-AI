"""Write the RKN order conditions of order p with n stages as an msolve input file (expanded, no parentheses,
integer coefficients; reduced modulo the prime if one is given).
Usage: python3 gen_ms.py p n lin|full prime out.ms [extra]
  extra: comma-separated list of 'c1=0', 'c<n>=1', ... (substitutions of nodes by integers)"""
import sys
import sympy as sp
from rkn_trees import trees_upto, rho, rhs_d, rhs_b, make_phi, is_linear

p, n, mode, prime, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]
A = [[sp.Integer(0)] * n for _ in range(n)]
vars_ = []
for i in range(n):
    for j in range(i):
        A[i][j] = sp.Symbol(f'a{i+1}_{j+1}'); vars_.append(A[i][j])
c = [sp.Symbol(f'c{i+1}') for i in range(n)]
d = [sp.Symbol(f'd{i+1}') for i in range(n)]
b = [sp.Symbol(f'b{i+1}') for i in range(n)]
subs = {}
if len(sys.argv) > 6:
    for item in sys.argv[6].split(','):
        if item == 'bhat0':                 # b = d (I - C)  (Lemma 6)
            for i in range(n):
                subs[b[i]] = d[i] * (1 - c[i])
        elif item in ('rho0', 'FF', 'TF', 'ROWS'):
            pass
        elif item.startswith('R'):          # repeated node c_j := c_i  (Lemma 5), item = 'R<i><j>'
            i, j = int(item[1]), int(item[2])
            subs[c[j - 1]] = c[i - 1]
        else:
            k, v = item.split('=')
            subs[sp.Symbol(k)] = sp.Integer(int(v))
vars_ += c + d + b
vars_ = [v for v in vars_ if v not in subs]
phi = make_phi(A, c, one=sp.Integer(1))
polys = []
for t in trees_upto(p):
    if mode == 'lin' and not is_linear(t):
        continue
    v = phi(t)
    for w, rhs, use in ((d, rhs_d(t), True), (b, rhs_b(t), rho(t) <= p - 1)):
        if not use:
            continue
        e = sp.expand((sum(w[i] * v[i] for i in range(n)) - sp.Rational(rhs.numerator, rhs.denominator)) * rhs.denominator)
        e = sp.expand(e.subs(subs).subs(subs).subs(subs))
        if e != 0:
            polys.append(e)
if len(sys.argv) > 6 and 'rho0' in sys.argv[6].split(','):
    # rho_0 = d A - d (I-C)^2 / 2 = 0 (columns 1..n), times 2
    for j in range(n):
        e = sp.expand(2 * sum(d[i] * A[i][j] for i in range(n)) - d[j] * (1 - c[j]) ** 2)
        e = sp.expand(e.subs(subs).subs(subs).subs(subs))
        if e != 0:
            polys.append(e)
flags = sys.argv[6].split(',') if len(sys.argv) > 6 else []
Ac = lambda k: [sum(A[i][j] * c[j] ** k for j in range(n)) for i in range(n)]
nu = lambda k: [Ac(k)[i] - c[i] ** (k + 2) / ((k + 1) * (k + 2)) for i in range(n)]
extra = []
if 'FF' in flags:
    # branch neither START nor END of (7,6): F_2 = F_3 = span{nu_0}: (c_i - c_1) nu_0_i = 0, nu_1 = (c_1/3) nu_0
    for i in range(n):
        extra.append((c[i] - c[0]) * nu(0)[i])
        extra.append(nu(1)[i] - c[0] / 3 * nu(0)[i])
if 'TF' in flags:
    # branch START only of (7,6): c_1 = 0 (impose by substitution c1=0), nu_0 = 0, F_3 = F_4 = span{u}, u = nu_1:
    # (c_i - c_2) u_i = 0, nu_2 = (c_2/2) u
    for i in range(n):
        extra.append(nu(0)[i])
        extra.append((c[i] - c[1]) * nu(1)[i])
        extra.append(nu(2)[i] - c[1] / 2 * nu(1)[i])
if 'ROWS' in flags:
    # Fhat_2 = Fhat_3 = span{rho_0}, supported on the class of c_n (bhat = 0; branches FF, TF of (7,6)):
    # (c_j - c_n) rho0_j = 0, (1-c_n)^2 rho1_j = 2 p_1(c_n) rho0_j
    p1 = lambda x: ((1 - x) - (1 - x ** 3) / 3) / 2
    rho0 = [sum(d[i] * A[i][j] for i in range(n)) - d[j] * (1 - c[j]) ** 2 / 2 for j in range(n)]
    rho1 = [sum(d[i] * c[i] * A[i][j] for i in range(n)) - d[j] * p1(c[j]) for j in range(n)]
    for j in range(n):
        extra.append((c[j] - c[n - 1]) * rho0[j])
        extra.append((1 - c[n - 1]) ** 2 * rho1[j] - 2 * p1(c[n - 1]) * rho0[j])
for e0 in extra:
    e = sp.expand(sp.together(sp.expand(e0.subs(subs).subs(subs).subs(subs))) * 12)
    e = sp.expand(sp.numer(sp.together(e)))
    if e != 0:
        polys.append(e)
polys = list(dict.fromkeys(polys))


def fmt(e):
    P = sp.Poly(e, *vars_)
    terms = []
    for mon, co in P.terms():
        co = int(co)
        if prime:
            co %= prime
            if co == 0:
                continue
        m = '*'.join(f'{x}^{k}' if k > 1 else f'{x}' for x, k in zip(vars_, mon) if k > 0)
        terms.append(f'{co}*{m}' if m else f'{co}')
    s = '+'.join(terms).replace('+-', '-')
    assert '(' not in s and ')' not in s
    return s if s else '0'


with open(out, 'w') as f:
    f.write(','.join(str(v) for v in vars_) + '\n')
    f.write(f'{prime}\n')
    f.write(',\n'.join(fmt(e) for e in polys) + '\n')
print(f'{out}: {len(vars_)} variables, {len(polys)} polynomials, characteristic {prime}')
