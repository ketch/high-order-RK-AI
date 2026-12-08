"""Runs the authors' full22.py in a scratch copy without the export and records every decision that depends on an interval containing 0 or on a comparison of intervals:
(1) predict22.py: the columns chosen by pivots() and the pivot in restrict(), for every evaluation of the fourteen equations (Krawczyk needs the same function at the center and on the box);
(2) join21.lin: conditions x unknowns and number of certified pivots, against the exact rank known from the proof. Writes the enclosures and the exact opening.
usage: ranks22.py COPY OPENING.json BLOCKS.json"""
import sys, os, json, shutil
from types import SimpleNamespace
copy, o1, o2 = map(os.path.abspath, sys.argv[1:4]); sys.path.insert(0, copy+'/cgpt/priority-work'); import predict22 as p, join21 as j, full22 as f, opening5 as op
calls = []; cur = None; piv0, res0, calc0 = p.pivots, p.restrict, p.calc
def pivots(M): ids = piv0(M); cur.append(('piv', len(M), len(M[0]), tuple(ids))); return ids
def restrict(L, g): z = [p.val(p.b.dot(g, u)) for u in L]; k = max(range(len(L)), key=lambda i: z[i].mig()); cur.append(('restrict', len(L), k, tuple(not x.has0() for x in z))); return res0(L, g)
def calc(v, sd, build=False):
    global cur; cur = []; w = max(p.val(x).rad() for x in v); out = calc0(v, sd, build); calls.append((p.iv(0).a if w == 0 else w, build, isinstance(v[0], p.I), cur)); return out
p.pivots, p.restrict, p.calc = pivots, restrict, calc; lin0, log = j.lin, []
def lin(M, t): log.append((len(M), len(M[0]), len(j.pivots(M)))); return lin0(M, t)
j.lin = lin; f.subprocess = SimpleNamespace(run=lambda a, check: shutil.copy(a[-1], o2)); run0 = op.run; keep = {}
def run(): keep['S'] = None; S = run0(); e = lambda x: [[str(c) for c in op.q(x).a.to_list()[::-1]], [str(c) for c in op.q(x).b.to_list()[::-1]]]; json.dump(dict(A=[[e(x) for x in r] for r in S.A], c=[e(x) for x in S.c], z=[e(x) for x in S.z], rows=[[o, [e(x) for x in g], [e(x) for x in r]] for o, g, r in S.rows], disc=e(op.E(op.disc))), open(o1, 'w')); return S
op.run = run; f.main()
print('evaluations of the fourteen equations:', len(calls))
for w, b, iv_, c in calls: print('   box radius %-9s gradients %-5s build %-5s decisions %d' % (p.iv and __import__('iv').ten(w), not iv_, b, len(c)))
dec = lambda c: [x[:3] if x[0] == 'restrict' else x for x in c]; noB = [dec(c[3]) for c in calls if not c[1]]; print('the center and the box, and all Newton steps, make the same choices:', all(c == noB[0] for c in noB)); [print('    choices:', x) for x in noB[0]]; B = [c[3] for c in calls if c[1]][0]
for x in B: print('   ', x)
print('every pivot list has full row rank:', all(x[1] == len(x[3]) for x in B if x[0] == 'piv'))
D = lambda deg, m: (m, deg, m); ex = [D(8, 5), (8, 7, 6), (8, 7, 6), D(9, 8), (9, 6, 5), (9, 6, 5), D(9, 7), (9, 7, 6), (10, 7, 6), D(9, 6), (9, 8, 7), (9, 8, 7), D(9, 5), (9, 9, 8), (9, 9, 8), (10, 6, 6)]+[(10, 6+i, min(10, 6+i)) for i in range(6)]+[(10, 12, 10)]*10
print('systems of join21.lin:', len(log), 'expected:', len(ex)); [print('  ', a, b, 'ok' if a == b else 'DIFFERENT') for a, b in zip(log, ex)]; print('all ranks as expected:', log == ex)
