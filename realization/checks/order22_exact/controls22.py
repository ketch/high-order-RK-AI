"""Negative controls for p22.py and for the tableaux: small changes must be noticed. usage: controls22.py SEED.pkl q10B_sc.jsonl TABLEAU_310 search/solutions/s56_p22_cgpt.txt"""
import sys
import p22, spans
from p22 import *
small = spans.small; setprec(3000); seed = load_seed(sys.argv[1]); dead = [x.is_zero() for x in seed[1]]; F = lambda v: system(v, seed, dead); no = lambda *a, **k: None; eps = R('1e-40'); v = newton(F, start(sys.argv[2]), 9, log=no)
def attempt(name, f):
    try: f(); print('CONTROL', name, ': PASSED')
    except ArithmeticError as e: print('CONTROL', name, ': rejected,', e)
    sys.stdout.flush()
attempt('predictor, unchanged', lambda: krawczyk(F, v, '1e-100'))
for i in (0, 5, 14): attempt('predictor, center, unknown %s + 1e-40' % NM[i], lambda: krawczyk(F, v[:i]+[v[i]+eps]+v[i+1:], '1e-100'))
for i in (0, 6, 13, 14, 15, 16): attempt('predictor, 1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda w: [x+eps if k == i else x for k, x in enumerate(F(w))], v, '1e-100'))
bad = (seed[0], seed[1][:8]+[seed[1][8]+eps]+seed[1][9:]); attempt('predictor, b_9 of the seed + 1e-40', lambda: krawczyk(lambda w: system(w, bad, dead), v, '1e-100'))
def show(name, r): print('   ', name, ': defects of the dense rows, orders 9 to 12:', *[small(r[k][0]) for k in (9, 10, 11, 12)], '; marks:', *[small(r[k][1]) for k in (9, 10, 11, 12)], flush=True)
# the three nonlinear equations violated by 1e-12, the fourteen others solved again: words must pass through order 11, trees only through order 10
for i in range(3):
    G = lambda w: [x-R('1e-12') if k == 14+i else x for k, x in enumerate(F(w))]; w = newton(G, v, 9, log=no); S, B_, mk = finish(w, seed, dead, log=no); print('r t^2 = 1e-12 for T%d instead of 0; change of the parameters %s' % (i+1, small(max(abs(a-b) for a, b in zip(w, v))))); show('words', test(S, B_, mk, arb('1e-150'), log=no, words=True)); show('all forests', test(S, B_, mk, arb('1e-150'), log=no))
S, B_, mk = finish(v, seed, dead, log=no); show('unchanged, words', test(S, B_, mk, arb('1e-150'), log=no, words=True)); show('unchanged, all forests', test(S, B_, mk, arb('1e-150'), log=no))
S.A[23][20] = S.A[23][20]+eps; show('a_24,21 + 1e-40, all forests', test(S, B_, mk, arb('1e-150'), log=no))
def load(fn):
    e = [l.split() for l in open(fn) if l[0] in 'ab']; A = [[arb(0)]*56 for _ in range(56)]; b = [arb(0)]*56
    for t in e:
        if t[0] == 'a': assert int(t[2]) < int(t[1]); A[int(t[1])-1][int(t[2])-1] = arb(t[3]).mid()
        else: b[int(t[1])-1] = arb(t[2]).mid()
    return A, b
for fn, tol in ((sys.argv[3], '1e-120'), (sys.argv[4], '1e-45')):
    A, b = load(fn); r = spans.trees(A, b, 22, arb(tol), log=no); print('tableau', fn.split('/')[-1], ': largest defect, orders 1 to 22:', small(max(r[k] for k in range(1, 23))), '; order 23:', small(r[23]), flush=True)
    if tol == '1e-120':
        for i, k in ((40, 30), (22, 3), (55, 54)): A, b = load(fn); A[i][k] += eps; r = spans.trees(A, b, 22, arb(tol), log=no); print('   a_%d,%d + 1e-40: orders 2, 6, 10, 14, 18, 22:' % (i+1, k+1), *[small(r[o]) for o in (2, 6, 10, 14, 18, 22)], flush=True)
