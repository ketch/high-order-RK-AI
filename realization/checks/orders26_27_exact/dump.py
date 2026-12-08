"""Runs the authors' programs in a scratch copy of the repository. Two purposes:
(1) audit: how often a discrete choice (pivot columns, rank decisions) is made anew inside Newton's and Krawczyk's steps (must be 0), which coordinates are fixed, which files are opened, the radius of the initial rho;
(2) the free rational numbers (gauges, charts, fixed coordinates) and the enclosures as plain data for the own programs, so that both formulations have the same zero. The proof works for any values of the free numbers for which the tests pass.
usage: dump.py COPY 26|27|pred OUT.json"""
import sys, os, runpy, json, pickle
from pathlib import Path
copy, what, out = Path(sys.argv[1]).resolve(), sys.argv[2], str(Path(sys.argv[3]).resolve()); C = copy/'cgpt/certify-26-27'; sys.path.insert(0, str(C)); files = set()
def hook(e, a):
    if e == 'open' and a and isinstance(a[0], (str, os.PathLike)) and str(os.path.abspath(a[0])).startswith(str(copy)) and os.path.isfile(a[0]): files.add(str(Path(a[0]).resolve().relative_to(copy)))
sys.addaudithook(hook); os.environ['RK_CERT_ORDER'] = '27' if what == 'pred' else what
import linear as li
n = [0]; pc, mr, kr, nw = li.pivot_columns, li.np.linalg.matrix_rank, li.krawczyk, li.newton; ranks = []
def p(M): n[0] += 1; return pc(M)
def q(*a, **k): n[0] += 1; r = mr(*a, **k); ranks.append(int(r)); return r
def wrap(f, name):
    def g(*a, **k): m, l = n[0], len(li.decisions); r = f(*a, **k); print('   %s: new choices %d; recorded choices before and after: %d %d' % (name, n[0]-m, l, len(li.decisions)), flush=True); return r
    return g
li.pivot_columns = p; li.np.linalg.matrix_rank = q; li.newton = wrap(nw, 'Newton'); li.krawczyk = wrap(kr, 'Krawczyk')
fr = lambda x: x.mid().str(200, radius=False); en = lambda x: (x.mid().str(1250, radius=False), x.rad().mag().str(10, radius=False))
if what == 'pred':
    g = runpy.run_path(str(C/'predict27.py'), run_name='__main__'); NM = 'y1 y2 y3 v3 y4 y5 v5 y6 v6 v6b y7 v7 v7b v7c x1 x2 x3 x4 y8 y9 y10 y11'.split(); idx = list(map(int, g['idx'])); print('   fixed coordinates:', [t for i, t in enumerate(NM) if i not in idx], '; largest radius of a starting coordinate', li.small(li.biggest([t.rad() for t in g['init']])))
    json.dump(dict(gauges=[[[fr(t) for t in a[0]], int(a[1]), fr(a[2])] if k < 7 else [fr(t) for t in a] for k, a in enumerate(g['gauges'])], decisions=[list(map(int, t)) for t in li.decisions], fixed=[t for i, t in enumerate(NM) if i not in idx]), open(out, 'w'))
else:
    import certificate as ce
    r0 = list(ranks); v = ce.initial(); ce.top(v); rho = v[11]; print('   rho of initial(): %s, radius %s; lambda: radius %s; radius of the other coordinates %s' % (rho.str(30), rho.rad().str(3), v[10].rad().str(3), li.small(li.biggest([t.rad() for i, t in enumerate(v) if i not in (10, 11)]))))
    ids = ce.cols(ce.jac(ce.top, v)[1]); L = []; print('   coordinates kept fixed:', [t for i, t in enumerate('d a x2 x3 x4 x5 x6 x7 y26 y27 lambda rho y3 y2'.split()) if i not in ids])
    def fun(x): w = v[:]; [w.__setitem__(i, t) for i, t in zip(ids, x)]; return ce.top(w)
    x = ce.newton(fun, [v[i] for i in ids], 4); box = ce.krawczyk(fun, x, '1e-133'); st = [ce.ad.loadx(t) for t in pickle.load(open(C/('tail%s.pkl' % what), 'rb'))]; print('   rank decisions at import (complement of JF at stage 22, not recorded in chart*.json):', r0); print("   rho in the authors' stored enclosure contains this rho: %s" % rho.inside(st[11]), '; stored box and this box overlap:', all((a-st[i]).has0() for a, i in zip(box, ids)))
    co = ce.cols; ce.cols = lambda M: (L.append((len(M), co(M))), L[-1][1])[1]; sys.argv = ['build.py']; g = runpy.run_path(str(C/'build.py'), run_name='__main__'); S = g['S']; LEN = [5, 3, 4, 5, 2, 3, 4, 5, 2, 3, 4, 5, 6, 2, 3, 4, 5, 6, 7]
    ix = [list(map(int, r)) for n_, r in L if n_ > 1]; ix = ix[-20:-1] if len(ix[-1]) == 13 else ix[-19:]; assert [len(t) for t in ix] == LEN, [len(t) for t in ix]; D = g['D']
    print('   equations at the enclosed zero: all contain 0: %s, <= %s' % (all(t.has0() for t in D['eq']+D['r3']+D['r2']), li.small(li.biggest(D['eq']))))
    json.dump(dict(ix=ix, nodes=[en(S.c[15+i]) for i in range(19)], functionals=[[en(t) for t in S.rows[-26+i][1]] for i in range(19)], V=[en(t) for t in g['V']], A=[[en(t) for t in r] for r in g['A']], b=[en(t) for t in g['bb']]), open(out, 'w'))
print('   files opened:', *sorted(files))
