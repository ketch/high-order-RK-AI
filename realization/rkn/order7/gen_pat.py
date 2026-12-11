"""Node-pattern systems for the branches START only (T) and neither (F) of (7,6) (NOTES.md Section 4).

T pattern 'T_<S>' (S = digits of the stages k in {3..6} with c_k = c_2; S may be empty, written T_):
  base: d-conditions, b = d(I-C), c_1 = 0, A1 = c^2/2, the TF column equations and the ROWS row equations;
  added: c_k = c_2 (k in S); for k in {3..6} not in S: c_k K_0(c_k) = 0 (c_k in Z0 = {0} and the Radau IA interior
  nodes) and (A c)_k = c_k^3/6; for k0 = min({3..6} - S): c_k0 (c_k0 - 2 c_2) = 0; z2 c_2 = 1 (c_2 != 0).
F pattern 'F_<S>' (S = digits of the stages k in {2..6} with c_k = c_1):
  base: d-conditions, b = d(I-C), the FF column and ROWS row equations;
  added: c_k = c_1 (k in S); for k in {2..6} not in S: omega(c_k) = 0 with omega = L4 + be L3 (be a new unknown)
  and (A 1)_k = c_k^2/2; for k0 = min({2..6} - S): c_k0 (c_k0 - 3 c_1) = 0; z1 c_1 = 1; z6 (1 - c_6) = 1.
Usage: python3 gen_pat.py NAME FORMAT out [prime]
"""
import sys
import sympy as sp
import gen7

name, form, out = sys.argv[1], sys.argv[2], sys.argv[3]
kind, S = name.split('_')
S = [int(x) for x in S]
t = sp.Symbol('t')
c = {k: sp.Symbol(f'c{k}') for k in range(1, 7)}
A = {(i, j): sp.Symbol(f'a{i}_{j}') for i in range(2, 7) for j in range(1, i)}
L3, L4 = gen7.monic_legendre(3, t), gen7.monic_legendre(4, t)
K0 = sp.expand(gen7.kernel_at(0, t) / 4)       # -35 t^3 + 60 t^2 - 30 t + 4
extra, newvars = [], []
if kind == 'T':
    vars_, ps = gen7.build(7, 6, 'bhat0,dropb,c1=0,TF,ROWS')
    cs = {**c, 1: sp.Integer(0)}
    Ac = lambda k: sum(A[(k, j)] * cs[j] for j in range(1, k))
    rest = [k for k in range(3, 7) if k not in S]
    extra += [c[k] - c[2] for k in S]
    for k in rest:
        extra += [c[k] * K0.subs(t, c[k]), 6 * Ac(k) - c[k] ** 3]
    if rest:
        k0 = min(rest)
        extra += [c[k0] * (c[k0] - 2 * c[2])]
    z2 = sp.Symbol('z2'); newvars.append(z2)
    extra += [z2 * c[2] - 1]
elif kind == 'F':
    vars_, ps = gen7.build(7, 6, 'bhat0,dropb,FF,ROWS')
    A1 = lambda k: sum(A[(k, j)] for j in range(1, k))
    rest = [k for k in range(2, 7) if k not in S]
    be = sp.Symbol('be'); newvars.append(be)
    om = sp.expand(70 * (L4 + be * L3))
    extra += [c[k] - c[1] for k in S]
    for k in rest:
        extra += [om.subs(t, c[k]), 2 * A1(k) - c[k] ** 2]
    if rest:
        k0 = min(rest)
        extra += [c[k0] * (c[k0] - 3 * c[1])]
    z1, z6 = sp.Symbol('z1'), sp.Symbol('z6'); newvars += [z1, z6]
    extra += [z1 * c[1] - 1, z6 * (1 - c[6]) - 1]
else:
    raise SystemExit('unknown kind')
vars_ = vars_ + newvars
ps = [sp.Poly(P.as_expr(), *vars_, domain='ZZ') for P in ps]
for e in extra:
    e = sp.expand(e)
    if e != 0:
        P = sp.Poly(e, *vars_, domain='QQ')
        import math
        den = math.lcm(*[int(sp.Rational(co).q) for co in P.coeffs()])
        ps.append(sp.Poly(sp.expand(e * den), *vars_, domain='ZZ'))
if form == 'ms':
    prime = int(sys.argv[4])
    body = [b for b in (gen7.fmt(P, vars_, prime) for P in ps) if b != '0']
    with open(out, 'x') as f:
        f.write(','.join(str(v) for v in vars_) + '\n' + f'{prime}\n' + ',\n'.join(body) + '\n')
else:
    with open(out, 'x') as f:
        f.write(f'// gen_pat.py {name}\n')
        f.write(f'ring R = 0, ({",".join(str(v) for v in vars_)}), dp;\n')
        f.write('ideal I =\n' + ',\n'.join(gen7.fmt(P, vars_) for P in ps) + ';\n')
print(f'{out}: {len(vars_)} variables, {len(ps)} polynomials')
