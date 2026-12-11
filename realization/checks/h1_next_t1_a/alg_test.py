"""alg_test.py -- checker A: positive test of mycl.py's algebraic-node path against check B's xclos.py.
W = {w in V_k : (J^j w)(+-sqrt 2) = 0, j = 0, 1} (rational conditions), whose special nodes include +-sqrt(2)."""
import sys, json, random, subprocess
import sympy as sp
from fractions import Fraction as Fr
import mycl as L
t = sp.Symbol('t'); s2 = sp.sqrt(2)
out = sys.argv[1]
for k in (6, 7):
    rows = []
    for j in (0, 1):
        for sgn in (1, -1):
            pass
        # functional w -> (J^j w)(xi) on t^a: a!/(a+j)! xi^(a+j)
        e = lambda xi: [sp.factorial(a) / sp.factorial(a + j) * xi ** (a + j) for a in range(1, k + 1)]
        ep, em = e(s2), e(-s2)
        rows.append([sp.nsimplify(sp.expand(p + q)) for p, q in zip(ep, em)])
        rows.append([sp.nsimplify(sp.expand((p - q) / s2)) for p, q in zip(ep, em)])
    rows = [[Fr(int(sp.fraction(v)[0]), int(sp.fraction(v)[1])) for v in r] for r in rows]
    ker = L.nullspace(rows, k)
    fn = '%s_k%d.txt' % (out, k)
    with open(fn, 'w') as fh:
        json.dump([[str(v) for v in r] + ['0'] for r in ker], fh)
    sp_ = L.Space(L.rows_to_polys(ker))
    lev, Sb, infos = L.closure(sp_, random.Random(3))
    print('k', k, 'x', sp_.x, 'b', sp_.b, 'mycl levels', lev, 'special factors', [i['factors'] for i in infos], flush=True)
    r = subprocess.run([sys.executable, '-B', '../h1_lemmaIprime_b/xclos.py', '1', fn], capture_output=True, text=True)
    print('   xclos:', r.stdout.strip().split('\n')[0], flush=True)
