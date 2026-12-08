"""Negative controls for a16.py, b16.py, b21.py: changes of 1e-40 must be noticed. usage: controls.py S31 S52 METHODFILE A16.pkl"""
import sys, pickle
from a16 import *
import spans
setprec(2600); q = lambda *a, **k: None
def load(fn):
    n = 0; e = []
    for l in open(fn):
        t = l.split(); e.append(t); n = max(n, int(t[1]))
    A = [[R(0)]*n for _ in range(n)]; b = [R(0)]*n
    for t in e:
        if t[0] == 'a': A[int(t[1])-1][int(t[2])-1] = arb(t[3]).mid()
        else: b[int(t[1])-1] = arb(t[2]).mid()
    return A, b
v = [arb(m).mid() for m, r in pickle.load(open(sys.argv[4], 'rb'))]; V, H = v[:19], v[19:]; eps = R('1e-40')
def attempt(name, f):
    try: f(); print(name, ': PASSED (control failed!)')
    except ArithmeticError as e: print(name, ': rejected,', e)
attempt('visible system, center shifted by 1e-40', lambda: krawczyk(visible, V[:13]+[V[13]+eps]+V[14:], '1e-60')); attempt('visible system, 1e-40 added to the last equation', lambda: krawczyk(lambda w: (lambda e: e[:-1]+[e[-1]+eps])(visible(w)), V, '1e-60'))
G = visdata(V); attempt('hidden system, 1e-40 added to S_12', lambda: krawczyk(lambda w: (lambda e: [e[0], e[1]+eps]+e[2:])(hidden_eq(G, w)[0]), H, '1e-70'))
for fn, p, (i, j) in ((sys.argv[1], 16, (19, 14)), (sys.argv[2], 21, (40, 30))):
    A, b = load(fn); out = []; r0 = spans.trees(A, b, p, R('1e-120'), log=q); A[i][j] += eps; r = spans.trees(A, b, p, R('1e-120'), log=q)
    print('file', fn, 'unchanged: max defect through order', p, spans.small(max(r0[k] for k in range(1, p+1))), '; order', p+1, spans.small(r0[p+1]), '; a_%d,%d + 1e-40:' % (i+1, j+1), [(k, spans.small(r[k])) for k in range(1, p+1)][:p:4], 'max', spans.small(max(r[k] for k in range(1, p+1))), flush=True)
print('done')
