"""Exact (properness) version of aa_family.py.  (1) Check exactly that the five quartics G of msolve's implicitization
(tmp/impl_0.out) vanish on the parametrization of the family surface.  (2) Write the bihomogeneous system in P^4 x P^4:
G(v) = 0, G(v') = 0, the six bilinear equations B(h(v), J v') = 0 (a = 0 and (H)); 25 affine charts v_i = 1, v'_k = 1,
modulo p.  If every chart is empty mod p, the system has no solution over Q-bar (the variety is proper over Z).
usage: python3 aa_proj.py p"""
import sys, subprocess, sympy as sp
p = int(sys.argv[1])
v = sp.symbols('v1:6'); w = sp.symbols('w1:6'); tau, s, t, r = sp.symbols('tau s t r')
txt = open('tmp/impl_0.out').read(); body = txt[txt.index('[') + 1: txt.rindex(']')]
G = [sp.sympify(g.strip().replace('^', '**')) for g in body.split(',')]
import os
if os.environ.get("ONLY"): G = [G[int(i)] for i in os.environ["ONLY"].split(",")]; print("using quartics", os.environ["ONLY"])
Q = 176 + 120 * tau + 18 * tau**2; Cub = 576 + 560 * tau + 177 * tau**2 + 18 * tau**3
pj = [-Cub * s**4, (3 * tau + 8) * Q * s**3, (-3 * tau - 6) * Q * s**2, tau * Q * s, Q]
print('quartics vanish on the parametrization:', [sp.expand(g.subs(dict(zip(v, pj)))) == 0 for g in G])
V = sum(v[j] * t**(j + 1) for j in range(5)); W = sum(w[j] * t**(j + 1) for j in range(5))
J = lambda f: sp.integrate(f.subs(t, r), (r, 0, t))
B = lambda f, g: sp.expand(sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1)))
o = sp.expand(J(V)); ow = sp.expand(J(W))
H = [J(o), t * J(o), J(J(o)), o, t * o, t**2 * o]
bil = [sp.expand(sp.fraction(sp.together(B(sp.expand(h), ow)))[0]) for h in H]
allp = G + [g.subs(dict(zip(v, w))) for g in G] + bil
res = []
for i in range(5):
    for k in range(5):
        sub = {v[i]: 1, w[k]: 1}
        polys = [sp.expand(e.subs(sub)) for e in allp]
        polys = [e for e in polys if e != 0]
        names = [str(x) for x in v if x != v[i]] + [str(x) for x in w if x != w[k]]
        fn = 'tmp/aaproj_%d_%d%d.ms' % (p, i + 1, k + 1)
        b = [str(e).replace('**', '^').replace(' ', '') for e in polys]
        assert all('(' not in x for x in b)
        open(fn, 'w').write(','.join(names) + '\n%d\n' % p + ',\n'.join(b) + '\n')
        pr = subprocess.run(['msolve', '-f', fn, '-g', '2', '-t', '1'], capture_output=True, text=True)
        out = pr.stdout.strip(); assert pr.returncode == 0 and 'rror' not in out + pr.stderr, (fn, pr.stderr)
        empty = out.endswith('[1]:'); res.append(empty)
        if not empty: print('chart v%d=1, w%d=1 NOT EMPTY:' % (i + 1, k + 1), out.split('#---')[-1][:600].replace('\n', ' '))
print('p', p, 'all 25 charts empty:', all(res))
