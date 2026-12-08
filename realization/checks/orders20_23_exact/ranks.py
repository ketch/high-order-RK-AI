"""Runs the authors' programs for orders 20 and 23 in a scratch copy and records every decision that depends on comparing intervals or on an interval that contains 0.
(1) Krawczyk's test needs one function: the choices of minors (select), of columns (pivots) and of the largest entry (max with key) must be the same in all evaluations of the equations, at the center and on the box.
(2) The number of certified pivots in every predecessor system must be the exact rank known from the kernel dimensions. usage: ranks.py COPY 20|23 BLOCKS.json [IDS.json]"""
import sys, json, builtins
copy, which, out = sys.argv[1:4]; sys.path.insert(0, copy+'/cgpt/certify-17-20-23'); sys.path.insert(0, copy+'/cgpt/priority-work'); cur = []; evals = []
def log(*x): cur.append(x)
import adjoint23 as ad, iv as ivm, join21 as j21
sel0 = ad.select
def select(rows, rank): r = sel0(rows, rank); log('select', len(rows), len(rows[0]), rank, tuple(r[0]), tuple(r[1])); return r
def lmax(*a, key=None, **k):
    if key is None: return builtins.max(*a, **k)
    L = list(a[0]) if len(a) == 1 else list(a); i = builtins.max(range(len(L)), key=lambda i: key(L[i])); v = key(L[i])
    if isinstance(v, int): log('max', len(L), i, 'mig > 0' if v > 0 else 'ZERO')
    return L[i]
piv0 = j21.pivots
def pivots(M): r = piv0(M); log('pivots', len(M), len(M[0]), tuple(r)); return r
ad.select = select; ad.max = lmax; lins = []; lin0 = j21.lin
def lin(M, t): lins.append((len(M), len(M[0]), len(piv0(M)))); return lin0(M, t)
j21.lin = lin
def wrap(f, name):
    def g(*a, **k):
        global cur
        keep, cur = cur, []
        try: r = f(*a, **k)
        finally: mine, cur = cur, keep
        w = builtins.max(ivm.val(x).rad() for x in a[0]); evals.append((name, w, any(isinstance(x, ivm.G) for x in a[0]), mine)); return r
    return g
kr0 = ivm.krawczyk; nt0 = ivm.newton; tests = []
def krawczyk(F, x0, r): n = len(evals); v, K = kr0(wrap(F, 'system'), x0, r); tests.append((len(x0), v, evals[n:])); return v, K
ad.krawczyk = krawczyk
def report():
    for n, v, E in tests:
        C = [e[3] for e in E]; print('Krawczyk test with %d equations: %s; evaluations: %s' % (n, v, ', '.join('box radius %s%s, %d choices' % (ivm.ten(w), ' with gradients' if g else '', len(c)) for _, w, g, c in E))); print('   the same choices in all evaluations:', all(c == C[0] for c in C), '; a maximum that is not certified positive:', any('ZERO' in c for e in C for c in e)); ps = [c for c in C[0] if c[0] == 'pivots']
        if ps: print('   column choices: %d; every one takes all available rows: %s' % (len(ps), all(len(c[3]) == (c[2] if which == '20' else c[1]) for c in ps)))   # front20: rows are coordinates; predict22: rows are the available functionals
def ranks(ex): print('systems of join21.lin: %d, expected %d' % (len(lins), len(ex))); print('   (conditions, unknowns, certified pivots):', lins); print('   all certified ranks equal the exact ranks:', lins == ex)
if which == '20':
    import visible20 as vis; vis.krawczyk = krawczyk; import seed20, front20 as fr
    for m in (vis, seed20, fr): m.select = select; m.max = lmax
    fr.krawczyk = krawczyk; sys.modules['join21'].pivots = pivots; keep = {}; s0 = fr.seed
    blocks, detail, V = fr.run20(); fr_ids = None; report(); L, B, marks = blocks; print('choices made once, after the tests (reconstruction):', [c for c in cur if c[0] != 'select']); n = len([c for c in cur if c[0] == 'pivots' and len(c[3]) != c[2]]); print('   column choices that do not take all available rows:', n)
    j21.pivots = piv0; import re; opening = eval(re.search(r'^opening=(.*)$', open(copy+'/cgpt/certify-17-20-23/build20.py').read(), re.M).group(1)); adj = j21.build(lambda: detail, marks, True, opening, [f for o, x, f in vis.D['stages']])
    D = lambda deg, m: [(m, deg, m)]*2; ex = D(8, 5)+[(8, 7, 6)]*2+D(9, 8)+[(9, 6, 5)]*2+D(9, 7)+[(9, 7, 6), (10, 7, 6)]+D(9, 6)+[(9, 8, 7)]*2+D(9, 5)+[(9, 9, 8)]*2+[(10, 6, 6)]+[(10, 6+i, min(10, 6+i)) for i in range(5)]+[(10, 11, 10)]*10; ranks(ex)
    from predictor23 import encode; json.dump(encode([adj, L, B, marks]), open(out, 'w')); v, A, w = fr.inp(); fs, ys = fr.stage_data(V); ff = (lambda v: fr.seed(v)+fr.predictor(v, fs, ys, V[2:5]))(ivm.independent(v)); json.dump(dict(ids=sel0([x.g for x in ff], 11)[1], blocks=out), open(sys.argv[4], 'w'))
elif which == '23':
    import predict22 as p; p.krawczyk = krawczyk; p.pivots = pivots; p.max = lmax; L, B, marks = p.certify(line=1); rec = cur[:]; report(); print('reconstruction of the predictor: pivot lists %d, all available rows taken in every one: %s' % (len([c for c in rec if c[0] == 'pivots']), all(len(c[3]) == c[1] for c in rec if c[0] == 'pivots'))); tests.clear(); cur.clear()
    import build23 as b3; b3.select = select; b3.lin = lin; V, pol = ad.certify(marks); report(); adj = b3.build(V, pol, marks)
    ex = [(8, 7, 6)]*2+[(9, 6, 5)]*2+[(9, 7, 6)]*2+[(9, 8, 7)]*2+[(10, 5+i, 5+i) for i in range(5) for _ in (0, 1)]+[(11, 6, 6)]+[(11, 6+i, 6+i) for i in range(6)]+[(11, 12, 11)]*11; ranks(ex); from predictor23 import encode; json.dump(encode([adj, L, B, marks]), open(out, 'w'))
