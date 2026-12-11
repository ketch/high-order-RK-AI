"""Node-pattern systems for the branch END only of (7,6) (NOTES.md Section 4).

Base: the 33 d-conditions of linear problems of order 7 with 6 stages, b = d(I-C) (b-conditions dropped: they are in the
ideal), c_6 = 1, rho_0 = dA - d(I-C)^2/2 = 0.  Added pattern equations (proved in NOTES.md Section 4, Case A1):
  R = roots of K(t) = 35 t^3 - 45 t^2 + 15 t - 1 (the interior nodes of the 4-point Radau IIA rule; K_1 / 4);
  T = stages in {2..5} with a node in R, S = {1} or {1, s} the stages with node c_1;
  for k in T: (A 1)_k = c_k^2/2 and (A c)_k = c_k^3/6 (v_k = 0);  c_1 = c_k0 / 3 with k0 = min T.
  Pattern i_kl (|T| = 4, c_k = c_l): K(c_k) = 0 for all k in T, c_k = c_l, and {c_k, c_m, c_n} = R by Vieta
      (e1 = 9/7, e2 = 3/7, e3 = 1/35), where {m, n} = T minus {k, l}.
  Pattern ii_s (|T| = 3): c_s = c_1, and the three nodes of T equal R as a set (Vieta).
Usage: python3 gen_patE.py NAME FORMAT out [prime]   (NAME = Ei_kl or Eii_s; FORMAT sing or ms)
"""
import sys
import itertools
import sympy as sp
import gen7

name, form, out = sys.argv[1], sys.argv[2], sys.argv[3]
vars_, ps = gen7.build(7, 6, 'bhat0,dropb,rho0,c6=1')
c = {k: sp.Symbol(f'c{k}') for k in range(1, 6)}
A = {(i, j): sp.Symbol(f'a{i}_{j}') for i in range(2, 7) for j in range(1, i)}
K = lambda x: 35 * x ** 3 - 45 * x ** 2 + 15 * x - 1
cs = {**c, 6: sp.Integer(1)}
A1 = lambda k: sum(A[(k, j)] for j in range(1, k))
Ac = lambda k: sum(A[(k, j)] * cs[j] for j in range(1, k))


def vieta(nodes):
    x, y, z = nodes
    return [7 * (x + y + z) - 9, 7 * (x * y + x * z + y * z) - 3, 35 * x * y * z - 1]


extra = []
if name.startswith('Ei_'):
    k, l = int(name[3]), int(name[4])
    T = [2, 3, 4, 5]
    m, n_ = [x for x in T if x not in (k, l)]
    extra += [K(c[x]) for x in T] + [c[k] - c[l]] + vieta([c[k], c[m], c[n_]])
elif name.startswith('Eii_'):
    s = int(name[4])
    T = [x for x in [2, 3, 4, 5] if x != s]
    extra += [c[s] - c[1]] + vieta([c[x] for x in T])
else:
    raise SystemExit('unknown pattern ' + name)
k0 = min(T)
extra += [3 * c[1] - c[k0]]
for k in T:
    extra += [2 * A1(k) - cs[k] ** 2, 6 * Ac(k) - cs[k] ** 3]
for e in extra:
    e = sp.expand(e)
    if e != 0:
        ps.append(sp.Poly(e, *vars_, domain='ZZ'))
if form == 'ms':
    prime = int(sys.argv[4])
    body = [gen7.fmt(P, vars_, prime) for P in ps]
    body = [b for b in body if b != '0']
    with open(out, 'x') as f:
        f.write(','.join(str(v) for v in vars_) + '\n' + f'{prime}\n' + ',\n'.join(body) + '\n')
else:
    with open(out, 'x') as f:
        f.write(f'// gen_patE.py {name}\n')
        f.write(f'ring R = 0, ({",".join(str(v) for v in vars_)}), dp;\n')
        f.write('ideal I =\n' + ',\n'.join(gen7.fmt(P, vars_) for P in ps) + ';\n')
print(f'{out}: {len(vars_)} variables, {len(ps)} polynomials')
